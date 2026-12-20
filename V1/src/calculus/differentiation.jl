"""Differentiate scalar coefficients and ordered operator products with respect to a real symbolic variable. Time-dependent atom labels and unverified noncommuting exponential derivatives are rejected."""
function differentiate(x::Union{Number,QExpr},variable;max_steps=100000,max_terms=10000,max_depth=256)
    full=x isa QExpr ? (ismorphism(x) ? domain(x) : x.sig.left) : ()
    ctx=zero_center_series_context(variable,0,full;max_steps,max_terms,max_depth)
    x isa QExpr && check_fixed_typing(x,ctx)
    result=ordered_derivative(x,ctx)
    x isa QExpr ? (ismorphism(x) ? expand(result;max_steps,max_terms,max_depth) : ordered_coefficient_normalize(result,full;max_steps,max_terms,max_depth)) : rational_scalar(result)
end

# Reusable internal ordered derivative for polynomial quantum ASTs.
function ordered_derivative(x,ctx)
    !series_depends(x,ctx) && return series_zero(x)
    x isa QExpr || return Symbolics.expand_derivatives(Symbolics.Differential(ctx.parameter)(x))
    x.atom!==nothing && series_error(ctx,x,"cannot differentiate dependent quantum labels")
    if x.op===:occupation
        return rebuild_occupation(x.args[1],ordered_derivative(x.args[2],ctx))
    elseif x.op===:overlap
        a,b=x.args
        return overlap(ordered_derivative(a,ctx),b)+overlap(a,ordered_derivative(b,ctx))
    elseif x.op===:trace
        return tr(ordered_derivative(only(x.args),ctx))
    elseif x.op===:add
        return foldl(+,(ordered_derivative(a,ctx) for a in x.args))
    elseif x.op in (:mul,:scale)
        a,b=x.args
        return ordered_derivative(a,ctx)*b+a*ordered_derivative(b,ctx)
    elseif x.op===:tensor
        return foldl(+,(foldl(tensor,Tuple(j==i ? ordered_derivative(a,ctx) : a for (j,a) in enumerate(x.args))) for i in eachindex(x.args)))
    elseif x.op===:adjoint
        return adjoint(ordered_derivative(only(x.args),ctx))
    elseif x.op in (:exp,:sin,:cos)
        a=only(x.args); da=ordered_derivative(a,ctx)
        expand(a*da-da*a;max_steps=ctx.max_steps,max_terms=ctx.max_terms,max_depth=ctx.max_depth).op===:zero || series_error(ctx,x,"noncommuting operator function derivative requires expansion first")
        return da*(x.op===:exp ? exp(a) : x.op===:sin ? cos(a) : -sin(a))
    elseif x.op===:power && x.args[2]>=0
        a,n=x.args
        da=ordered_derivative(a,ctx)
        return foldl(+,(a^j*da*a^(n-1-j) for j in 0:n-1);init=series_zero(x))
    end
    series_error(ctx,x,"unsupported quantum derivative; provide a series_rule")
end
