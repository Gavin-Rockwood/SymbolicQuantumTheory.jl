function series_factors(x)
    x isa QExpr && x.op===:mul ? vcat(series_factors(x.args[1]),series_factors(x.args[2])) : Any[x]
end
function series_conjugation(x,ctx)
    factors=series_factors(x)
    for i in 1:length(factors)-2, j in i+2:length(factors)
        result=series_conjugate_factors(factors[i:j],ctx)
        result===nothing && continue
        if i>1
            result=series_mul(series_coefficients(foldl(*,factors[1:i-1]),ctx),result,ctx)
        end
        if j<length(factors)
            result=series_mul(result,series_coefficients(foldl(*,factors[j+1:end]),ctx),ctx)
        end
        return result
    end
    nothing
end
function series_conjugate_factors(factors,ctx)
    left,right=first(factors),last(factors)
    left isa QExpr && right isa QExpr && left.op===:exp && right.op===:exp || return nothing
    g=only(left.args)
    isequal(g.sig,only(right.args).sig) || return nothing
    series_iszero(series_clean(g+only(right.args),ctx)) || return nothing
    middle=foldl(*,factors[2:end-1])
    middle isa QExpr && isendo(middle) || return nothing
    constant,rest=series_split_exponent(g,ctx)
    full=normalform_space((g,middle),nothing)
    embed(v)=normalform(v;space=full,max_steps=ctx.max_steps,max_terms=ctx.max_terms,max_depth=ctx.max_depth)
    rest=Any[embed(v) for v in rest]
    term=Any[embed(v) for v in series_coefficients(middle,ctx)]
    out=copy(term)
    r=findfirst(v->!series_iszero(v),rest[2:end])
    if r!==nothing
        for k in 1:div(ctx.order,r)
            term=series_scale(1//big(k),series_add(series_mul(rest,term,ctx),
                series_scale(-1,series_mul(term,rest,ctx),ctx),ctx),ctx)
            out=series_add(out,term,ctx)
        end
    end
    if !series_iszero(constant)
        out=Any[series_clean(exp(constant)*v*exp(-constant),ctx) for v in out]
    end
    out
end
