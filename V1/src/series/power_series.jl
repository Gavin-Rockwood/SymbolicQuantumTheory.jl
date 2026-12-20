"""Recursively return `context.order+1` ordinary Taylor coefficients for an extension rule."""
function series_coefficients(x,ctx::SeriesContext)
    haskey(ctx.cache,x) && return copy(ctx.cache[x])
    series_step!(ctx)
    ctx.depth+=1
    try
        ctx.depth<=ctx.max_depth || series_error(ctx,x,"exceeded max_depth=$(ctx.max_depth)")
        values=series_compute(x,ctx)
        values=series_validate(values,x,ctx)
        ctx.cache[x]=copy(values)
        values
    finally
        ctx.depth-=1
    end
end
function series_compute(x,ctx)
    !series_depends(x,ctx) && return series_constant(x,ctx)
    if isequal(x,ctx.parameter)
        a=series_constant(ctx.center,ctx)
        ctx.order>0 && (a[2]=1)
        return a
    end
    if x isa QExpr
        x.atom!==nothing && series_error(ctx,x,"parameter-dependent quantum atom labels/payloads are unsupported")
        if x.op===:occupation
            return Any[rebuild_occupation(x.args[1],c) for c in series_coefficients(x.args[2],ctx)]
        elseif x.op===:overlap
            a,b=map(k->series_coefficients(k,ctx),x.args)
            return Any[foldl(+, (overlap(a[j+1],b[n-j+1]) for j in 0:n)) for n in 0:ctx.order]
        elseif x.op===:trace
            return Any[tr(c) for c in series_coefficients(only(x.args),ctx)]
        end
        x.op in (:bound,:resolution) && series_error(ctx,x,"parameter-dependent accumulation bounds/payloads are unsupported")
    elseif x isa Complex
        return series_add(series_coefficients(real(x),ctx),
            series_scale(im,series_coefficients(imag(x),ctx),ctx),ctx)
    end
    u=x isa QExpr ? x : SymbolicUtils.unwrap(x)
    TI.iscall(u) || series_error(ctx,x,"unsupported dependent payload")
    head=TI.operation(u); args=Tuple(series_unwrap(a) for a in TI.arguments(u))
    # Const-wrapped quantum operands in scalar overlaps/traces are not scalar calculus.
    any(a->series_hidden_quantum(a,ctx) || (!(x isa QExpr) && a isa QExpr && series_depends(a,ctx)),args) && series_error(ctx,x,
        "parameter dependence inside a formal quantum scalar payload is unsupported")
    head in (qbound,qoverlap,qtrace) && series_error(ctx,x,"dependent formal quantum scalar or accumulation payload is unsupported")
    head in (abs,sign,floor,ceil) && series_error(ctx,x,"nonanalytic scalar function requires a custom local rule")
    for rule in ctx.rules
        values=series_rule(rule,head,args,ctx)
        values===nothing || return values
    end
    if head===(+)
        return foldl((a,b)->series_add(a,b,ctx),map(a->series_coefficients(a,ctx),args))
    elseif head===(*)
        if x isa QExpr && ctx.optimize && isempty(ctx.rules)
            result=series_conjugation(x,ctx)
            result===nothing || return result
        end
        return foldl((a,b)->series_mul(a,b,ctx),map(a->series_coefficients(a,ctx),args))
    elseif head===tensor
        return foldl((a,b)->series_tensor(a,b,ctx),map(a->series_coefficients(a,ctx),args))
    elseif head===(/)
        return series_mul(series_coefficients(args[1],ctx),series_inverse(series_coefficients(args[2],ctx),ctx),ctx)
    elseif head===(^) && args[2] isa Integer
        return series_power(series_coefficients(args[1],ctx),args[2],ctx)
    elseif head===adjoint || head===conj
        return Any[adjoint(a) for a in series_coefficients(only(args),ctx)]
    end
    if !(x isa QExpr) && (head===sqrt ||
            (head===(^) && args[2] isa Real && !(args[2] isa Symbolics.Num) && !isinteger(args[2])))
        base=series_coefficients(args[1],ctx)
        series_iszero(base[1]) && series_error(ctx,x,"nonanalytic root or fractional power at the center")
    end
    result=series_builtin(head,args,x,ctx)
    result===nothing ? series_fallback(x,ctx) : result
end
function series_hidden_quantum(x,ctx)
    x isa QExpr && return false # ordinary quantum AST arguments are handled recursively
    u=SymbolicUtils.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic || return false
    if SymbolicUtils.isconst(u)
        v=SymbolicUtils.unwrap_const(u)
        return v isa QExpr && series_depends(v,ctx)
    end
    TI.iscall(u) && any(a->series_hidden_quantum(a,ctx),TI.arguments(u))
end

"""
    power_series(expr; order, at=nothing, parameter=nothing, center=0, rules=(),
                 max_steps=100000, max_terms=10000, max_depth=256)

With no parameter, expand a top-level `exp(argument)`, `sin(argument)`, or
`cos(argument)` through the given power of the whole argument about zero.
With a parameter, expand through `order` in `(parameter-center)`.
Higher terms are omitted, not proven zero; no convergence claim is made.
The parameter must be an atomic real Symbolics variable and the center a real,
parameter-independent scalar. Complex coefficients are supported. Symbolic
reciprocals are conditional on nonzero center denominators. Dependent quantum
labels and quantum inverses are unsupported. Operator `exp`, `sin`, and `cos`
use ordered powers. A nonzero constant argument must commute with the retained
coefficients. Extend functions with `series_rule` and a call-local `rules` tuple.

Pass `at=target` to expand every structurally equal occurrence of that
subexpression. The expansion options apply to the target alone. An absent
target leaves the expression unchanged.
"""
function power_series(x;at=nothing,parameter=nothing,center=0,order,rules=(),max_steps=100000,
                      max_terms=10000,max_depth=256)
    if at!==nothing
        x isa Union{Number,QExpr} || throw(ArgumentError("expected a scalar or QExpr"))
        return substitute_selected(x,at) do target
            power_series(target;parameter,center,order,rules,max_steps,max_terms,max_depth)
        end
    end
    options=(;order,rules,max_steps,max_terms,max_depth,optimize=true)
    parameter===nothing || return _power_series(x;parameter,center,options...)
    scalarzero(center) || throw(ArgumentError("a nonzero center requires an explicit parameter"))
    node=x isa QExpr ? x : SymbolicUtils.unwrap(x)
    TI.iscall(node) || throw(ArgumentError("argument expansion requires a top-level exp, sin, or cos call"))
    f=TI.operation(node)
    f in (exp,sin,cos) || throw(ArgumentError("argument expansion requires a top-level exp, sin, or cos call"))
    argument=series_unwrap(only(TI.arguments(node)))
    scale=Symbolics.variable(gensym(:series_argument))
    polynomial=_power_series(f(scale*argument);parameter=scale,center=0,options...)
    substitute(polynomial,Dict(scale=>1))
end
function _power_series(x;parameter,center=0,order,rules=(),max_steps=100000,
                       max_terms=10000,max_depth=256,optimize=true)
    p=SymbolicUtils.unwrap(parameter)
    parameter isa Symbolics.Num && p isa SymbolicUtils.BasicSymbolic &&
        !SymbolicUtils.isconst(p) && !TI.iscall(p) ||
        throw(ArgumentError("parameter must be an atomic real Symbolics variable"))
    order isa Integer && !(order isa Bool) && 0<=order<max_terms ||
        throw(ArgumentError("order must be a nonnegative integer (not Bool), smaller than max_terms"))
    center isa Real || throw(ArgumentError("center must be a real scalar"))
    center isa AbstractFloat && !isfinite(center) && throw(ArgumentError("center must be finite"))
    all(v->v isa Integer && !(v isa Bool) && v>0,(max_steps,max_terms,max_depth)) ||
        throw(ArgumentError("expansion budgets must be positive integers"))
    rules isa Tuple || throw(ArgumentError("rules must be an immutable tuple"))
    ctx=SeriesContext(parameter,center,Int(order),rules,max_steps,max_terms,max_depth,0,0,Dict{Any,Vector{Any}}(),optimize)
    series_depends(center,ctx) && throw(ArgumentError("center must be independent of parameter"))
    x isa Union{Number,QExpr} || throw(ArgumentError("expected a scalar or QExpr"))
    x isa QExpr && check_fixed_typing(x,ctx)
    !series_depends(x,ctx) && return x
    values=series_coefficients(x,ctx)
    delta=parameter-center
    result=values[1]
    for n in 1:ctx.order
        series_iszero(values[n+1]) && continue
        result=result+delta^n*values[n+1]
    end
    x isa QExpr && result.op===:zero ? zerooperator(x.sig) : result
end
