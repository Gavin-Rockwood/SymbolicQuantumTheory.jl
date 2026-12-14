function expand_finite(x::QExpr)
    x.op in (:bound,:resolution) || return qwalk(y-> y isa QExpr && y.op in (:bound,:resolution) ? expand_finite(y) : nothing,x)
    idx,m,body=x.args[1:3]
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
            head=TI.operation(ux)
            rebuilt=rebuild_custom_scalar(head,args)
            rebuilt===nothing || return rebuilt
            head in (real,imag) && only(args) isa Complex && return head(only(args))
            return Symbolics.wrap(TI.maketerm(typeof(ux),TI.operation(ux),args,TI.metadata(ux)))
        end
        return x
    end
    args=map(SymbolicUtils.unwrap_const,TI.arguments(ux)); idx,m,body=args
    m isa CountingMeasure || throw(ArgumentError("continuous integral is formal"))
    sum(substitute(body,Dict(indexvalue(idx)=>v,idx=>v)) for v in m.values)
end
