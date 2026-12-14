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
    special=b.atom.data.family.action_hook(a,b)
    special===nothing || return validate_replacement(raw(:mul,(a,b),productsig(a,b)),special)
    v=eigenvalue(a,b)
    v===nothing || return v*b
    if a.op===:power && a.args[2]>1
        # Apply one known step locally without expanding the power into a
        # polynomial. Further steps run under simplify's normal work limits.
        base,n=a.args
        step=eigen_action(base,b)
        step===nothing || return base^(n-1)*step
    end
    if a isa QExpr && a.op===:exp
        value=eigenvalue(only(a.args),b)
        value===nothing || return eigen_exponential(value)*b
    end
    nothing
end

function eigen_exponential(value)
    iszero(value) && return 1
    if value isa Complex{<:Symbolics.Num} && iszero(real(value))
        angle=imag(value)
        return complex(cos(angle),sin(angle))
    end
    exp(value)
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
    if a.op in (:power,:exp,:sin,:cos)
        v=eigenvalue(a.args[1],b)
        v===nothing && return nothing
        return a.op===:power ? v^a.args[2] : a.op===:exp ? eigen_exponential(v) :
            operator_trig_function(a.op)(v)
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
