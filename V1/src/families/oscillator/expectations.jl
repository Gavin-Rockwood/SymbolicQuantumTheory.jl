function oscillator_expectation(a,k)
    k.atom!==nothing && k.atom.kind===:eigenket || return nothing
    isequal(a.sig,Signature(k.sig.left,k.sig.left)) || return nothing
    d=k.atom.data
    d.family.kind===:coherent && normalization(k)===true || return nothing
    if isgen(a) && a.atom.data.label===nothing && isequal(a.atom.data.space,d.family.space)
        v=only(d.labels); name=a.atom.name
        name===:a && return v
        name===:adag && return conj(v)
        name===:n && return conj(v)*v
        name===:x && return (v+conj(v))/SQRT_TWO
        name===:p && return (v-conj(v))/(im*SQRT_TWO)
    end
    if a.op===:power && a.args[2]==2 && isgen(a.args[1]) && a.args[1].atom.name in (:x,:p)
        mean=oscillator_expectation(a.args[1],k)
        mean===nothing || return mean^2+1//2
    end
    a.op===:identity && return 1
    a.op===:scale && begin
        v=oscillator_expectation(a.args[2],k)
        return v===nothing ? nothing : a.args[1]*v
    end
    if a.op===:add
        values=map(t->oscillator_expectation(t,k),a.args)
        any(isnothing,values) || return sum(values)
    end
    if a.op===:mul && isequal(a,to_ladder(operators(d.family.space).n))
        v=only(d.labels); return conj(v)*v
    end
    nothing
end
