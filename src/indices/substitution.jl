function substitute_bound(x::QExpr,replacements)
    idx,m,body=x.args[1:3]
    filtered=Dict(k=>v for (k,v) in replacements if !isequal(k,idx) && !isequal(k,indexvalue(idx)))
    # Rename the binder before substitution whenever a replacement contains it.
    occurs(v)=contains_index(v,idx)
    if any(occurs,values(filtered))
        fresh=Index(idx.name,m)
        body=substitute(body,Dict(indexvalue(idx)=>indexvalue(fresh),idx=>fresh)); idx=fresh
    end
    body=substitute(body,filtered)
    x.op===:resolution ? rebuild_resolution(idx,m,body,x.args[4]) : rebuild_bound(idx,m,body)
end

function scalar_substitute_bound(idx,m,body,replacements)
    # Reuse exactly the same binder hygiene as quantum-valued accumulation.
    dummy=raw(:bound,(idx,m,body),Signature())
    substitute_bound(dummy,replacements)
end

function contains_index(v,idx)
    (isequal(v,idx) || isequal(v,indexvalue(idx))) && return true
    v isa Index && return false
    if v isa QExpr
        any(a -> contains_index(a,idx),v.args) && return true
        if v.atom!==nothing
            v.atom.kind===:generator && return contains_index(v.atom.data.label,idx)
            v.atom.kind===:eigenket && return any(a->contains_index(a,idx),v.atom.data.labels)
        end
        return false
    end
    v isa Complex && return contains_index(real(v),idx) || contains_index(imag(v),idx)
    uv=SymbolicUtils.unwrap(v)
    if uv isa SymbolicUtils.BasicSymbolic
        if SymbolicUtils.isconst(uv)
            val=SymbolicUtils.unwrap_const(uv)
            val===uv || return contains_index(val,idx)
        elseif TI.iscall(uv)
            return any(a->contains_index(a,idx),TI.arguments(uv))
        end
    end
    false
end
