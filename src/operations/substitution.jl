function substitute(x::QExpr, replacements::AbstractDict)
    ismorphism(x) && return morphism_substitute(x,replacements)
    haskey(replacements,x) && return replacements[x]
    if x.atom!==nothing && x.atom.kind===:generator
        d=x.atom.data
        return generator(d.space,x.atom.name;label=substitute(d.label,replacements))
    end
    if x.atom!==nothing && x.atom.kind===:eigenket
        d=x.atom.data
        ls=map(v -> substitute(v,replacements),d.labels)
        return ket(d.family,ls...;degeneracy=substitute(d.degeneracy,replacements),normalized=d.normalized)
    end
    x.op===:bound && return substitute_bound(x,replacements)
    if x.op===:occupation
        local_replacements=Dict(k=>v for (k,v) in replacements if !any(c->isequal(k,c),occupation_coordinates(occupation_tuple(x.args[1]))))
        ns=x.args[1] isa Tuple ? map(n->substitute(n,local_replacements),x.args[1]) : substitute(x.args[1],local_replacements)
        return rebuild_occupation(ns,substitute(x.args[2],local_replacements))
    end
    isempty(x.args) && return x
    args=map(a->substitute(a,replacements),x.args)
    TI.maketerm(QExpr,TI.operation(x),args,nothing)
end
function substitute(x,replacements::AbstractDict)
    haskey(replacements,x) && return replacements[x]
    x isa Index && return haskey(replacements,indexvalue(x)) ? replacements[indexvalue(x)] : x
    x isa Complex && return substitute(real(x),replacements)+im*substitute(imag(x),replacements)
    ux=SymbolicUtils.unwrap(x)
    if ux isa SymbolicUtils.BasicSymbolic
        if SymbolicUtils.isconst(ux)
            v=SymbolicUtils.unwrap_const(ux)
            return substitute(v,replacements)
        elseif TI.iscall(ux)
            if TI.operation(ux)===qbound
                idx,m,body=map(SymbolicUtils.unwrap_const,TI.arguments(ux))
                return scalar_substitute_bound(idx,m,body,replacements)
            end
            args=map(a->substitute(a,replacements),TI.arguments(ux))
            if TI.operation(ux)===qfactorial && only(args) isa Number && !(only(args) isa Symbolics.Num)
                return qfactorial(only(args))
            end
            rebuilt=TI.maketerm(typeof(ux),TI.operation(ux),args,TI.metadata(ux))
            return Symbolics.wrap(rebuilt)
        end
        return Symbolics.substitute(x,replacements)
    end
    x
end
