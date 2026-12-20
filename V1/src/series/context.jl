"""Context passed to `series_rule`; use `series_coefficients` and `series_depends` in extensions."""
mutable struct SeriesContext
    parameter::Any
    center::Any
    order::Int
    rules::Tuple
    max_steps::Int
    max_terms::Int
    max_depth::Int
    steps::Int
    depth::Int
    cache::Dict{Any,Vector{Any}}
    optimize::Bool
end

"""Return whether a supported expression or payload contains the context's parameter."""
function series_depends(x, ctx::SeriesContext)
    isequal(x,ctx.parameter) && return true
    x isa QExpr && return any(a->series_depends(a,ctx),x.args) ||
        (x.atom !== nothing && series_depends(x.atom.data,ctx))
    x isa Index && return series_depends(indexvalue(x),ctx) || series_depends(x.measure,ctx)
    x isa CountingMeasure && return series_depends(x.values,ctx)
    x isa Union{Tuple,NamedTuple,AbstractArray} && return any(a->series_depends(a,ctx),x)
    x isa Complex && return series_depends(real(x),ctx) || series_depends(imag(x),ctx)
    u=SymbolicUtils.unwrap(x)
    if u isa SymbolicUtils.BasicSymbolic
        SymbolicUtils.isconst(u) && return series_depends(SymbolicUtils.unwrap_const(u),ctx)
        return TI.iscall(u) && any(a->series_depends(a,ctx),TI.arguments(u))
    end
    false
end
series_zero(x::QExpr)=zerooperator(x.sig)
series_zero(x)=0
series_iszero(x::QExpr)=x.op===:zero
series_iszero(x)=scalarzero(simplify_scalar_coefficient(x))
function series_step!(ctx)
    ctx.steps+=1
    ctx.steps<=ctx.max_steps || throw(ArgumentError("power_series exceeded max_steps=$(ctx.max_steps)"))
end
function series_clean(x,ctx)
    series_step!(ctx)
    x isa QExpr && isendo(x) && return expand(x; max_steps=ctx.max_steps,
        max_terms=ctx.max_terms,max_depth=ctx.max_depth)
    x isa QExpr ? x : simplify_scalar_coefficient(x)
end
function series_error(ctx,x,reason)
    throw(ArgumentError("power_series of $x in $(ctx.parameter) at $(ctx.center): $reason"))
end

"""
    series_rule(rule, head, arguments, context)

Extend this method for a rule object passed in `power_series(...; rules=(rule,))`.
Return `order+1` ordinary coefficients, independent of `context.parameter`, or
`nothing` to decline. Rules run in tuple order, before builtins and differentiation.
Use `series_coefficients(argument, context)` for recursive expansion.
"""
series_rule(rule,head,args,ctx::SeriesContext)=nothing

function series_unwrap(x)
    u=SymbolicUtils.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic || return x
    SymbolicUtils.isconst(u) ? SymbolicUtils.unwrap_const(u) : Symbolics.wrap(u)
end
# Preserve exact special values and otherwise retain symbolic transcendental calls.
function series_evaluate(x,replacements; derivative_literals=false)
    x isa Complex && return series_evaluate(real(x),replacements;derivative_literals)+
        im*series_evaluate(imag(x),replacements;derivative_literals)
    x=series_unwrap(x)
    haskey(replacements,x) && return replacements[x]
    if x isa AbstractFloat && derivative_literals && isfinite(x) && isinteger(x)
        return BigInt(x)
    end
    u=SymbolicUtils.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic && TI.iscall(u) || return x
    f=TI.operation(u)
    args=map(a->series_evaluate(a,replacements;derivative_literals),TI.arguments(u))
    if length(args)==1 && scalarzero(only(args))
        f in (sin,tan,sinh,tanh,sqrt) && return 0
        f in (cos,cosh,exp) && return 1
        f===log && throw(ArgumentError("power_series: logarithmic singularity at center"))
    end
    f===log && length(args)==1 && scalarone(only(args)) && return 0
    if f===(^) && args[2] isa Number && !(args[2] isa Symbolics.Num) && args[2]<0 && scalarzero(args[1])
        throw(ArgumentError("power_series: singular negative power at center"))
    end
    if f===(/)
        scalarzero(args[2]) && throw(ArgumentError("power_series: pole at center"))
        return args[1]*exactinv(args[2])
    elseif f===(^) && args[2] isa Integer && args[2]<0
        return exactinv(args[1])^(-big(args[2]))
    end
    f in (+,-,*,^) && return f(args...)
    Symbolics.wrap(TI.maketerm(typeof(u),f,args,TI.metadata(u)))
end
