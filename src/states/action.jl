function occupation_state_value(n,state)
    state isa QExpr || return nothing
    state.atom!==nothing && state.atom.kind===:eigenket && return eigenvalue(n,state)
    if state.op===:mul && all(isket,state.args)
        for child in state.args
            value=occupation_state_value(n,child)
            value===nothing || return value
        end
    end
    nothing
end
function eigen_action(a,b)
    if a isa QExpr && a.op===:occupation && b isa QExpr && isket(b)
        ns=occupation_tuple(a.args[1])
        values=map(n->occupation_state_value(n,b),ns)
        if !any(isnothing,values)
            levels=a.args[1] isa Tuple ? values : only(values)
            return occupation_value(a.args[2],levels)*b
        end
    end
    b isa QExpr && b.atom!==nothing && b.atom.kind===:eigenket || return nothing
    special=canonical_action(a,b)
    special===nothing || return special
    v=eigenvalue(a,b)
    v===nothing || return v*b
    special = angular_action(a, b)
    special === nothing || return special
    if a isa QExpr && a.op===:exp
        value=eigenvalue(only(a.args),b)
        value===nothing || return exp(value)*b
    end
    nothing
end
function eigenvalue(a,b)
    a.op===:scale && begin
        v=eigenvalue(a.args[2],b); return v===nothing ? nothing : a.args[1]*v
    end
    a.op===:identity && return 1
    if a.op===:occupation
        a.args[1] isa Tuple && return nothing
        v=eigenvalue(a.args[1],b)
        return v===nothing ? nothing : occupation_value(a.args[2],v)
    end
    if a.op===:power || a.op===:exp
        v=eigenvalue(a.args[1],b)
        v===nothing && return nothing
        return a.op===:power ? v^a.args[2] : exp(v)
    end
    if a.op===:add || a.op===:mul
        vs=map(t->eigenvalue(t,b),a.args)
        any(isnothing,vs) && return nothing
        return a.op===:add ? sum(vs) : prod(vs)
    end
    f=b.atom.data.family
    for (o,v) in zip(f.observables,f.eigenvalues)
        isequal(a,o) && return v(b.atom.data.labels...)
    end
    nothing
end
