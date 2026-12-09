function expand_finite(x::QExpr)
    x.op===:bound || return qwalk(y-> y isa QExpr && y.op===:bound ? expand_finite(y) : nothing,x)
    idx,m,body=x.args
    m isa CountingMeasure || throw(ArgumentError("continuous integrals cannot be finitely expanded"))
    isempty(m.values) && return zerooperator(body.sig)
    foldl(+,(substitute(body,Dict(indexvalue(idx)=>v,idx=>v)) for v in m.values))
end
function expand_finite(x::Number)
    x isa Complex && return expand_finite(real(x))+im*expand_finite(imag(x))
    ux=SymbolicUtils.unwrap(x)
    if !(TI.iscall(ux) && TI.operation(ux)===qbound)
        if TI.iscall(ux)
            args=map(a->expand_finite(Symbolics.wrap(a)),TI.arguments(ux))
            return Symbolics.wrap(TI.maketerm(typeof(ux),TI.operation(ux),args,TI.metadata(ux)))
        end
        return x
    end
    args=map(SymbolicUtils.unwrap_const,TI.arguments(ux)); idx,m,body=args
    m isa CountingMeasure || throw(ArgumentError("continuous integral is formal"))
    sum(substitute(body,Dict(indexvalue(idx)=>v,idx=>v)) for v in m.values)
end
