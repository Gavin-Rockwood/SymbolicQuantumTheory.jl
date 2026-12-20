function distribute_product(a, b)
    a.op===:add && return foldl(+,(distribute_product(t,b) for t in a.args))
    b.op===:add && return foldl(+,(distribute_product(a,t) for t in b.args))
    return a*b
end

function distribute_quantum(x)
    x isa QExpr || return x
    isempty(x.args) && return x
    args=map(a->a isa QExpr ? distribute_quantum(a) : a,x.args)
    if x.op===:mul
        return distribute_product(args...)
    elseif x.op===:power && args[2]>=0
        return foldl(distribute_product,ntuple(_->args[1],args[2]);init=identityoperator(x.sig.left))
    elseif x.op===:scale && args[2].op===:add
        return foldl(+,(args[1]*t for t in args[2].args))
    end
    TI.maketerm(QExpr,TI.operation(x),args,nothing)
end
