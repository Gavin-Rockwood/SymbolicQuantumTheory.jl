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

function declared_observable(a, k)
    k.atom !== nothing && k.atom.kind === :eigenket || return nothing
    findfirst(o -> isequal(a, o), k.atom.data.family.observables)
end

function has_declared_action(a, member)
    hook = member.family.action_hook
    hook isa FamilyActions || return false
    while family_action_index(hook, a, member) === nothing
        a.op === :power && a.args[2] > 1 || return false
        a = first(a.args)
    end
    return true
end

# Preserve an exact declaration before simplification can rewrite its operands.
function declared_product(a, b)
    if a.op === :adjoint && isbra(a) && isoperator(b)
        k = only(a.args)
        k.atom !== nothing && k.atom.kind === :eigenket || return false
        a, b = adjoint(b), k
    end
    b.atom !== nothing && b.atom.kind === :eigenket || return false
    has_declared_action(a, b.atom.data) && return true
    while declared_observable(a, b) === nothing
        a.op in (:power, :exp, :sin, :cos) || return false
        a = first(a.args)
    end
    true
end

function eigenvalue(a,b)
    i = declared_observable(a,b)
    if i !== nothing
        d = b.atom.data
        return d.family.eigenvalues[i](d.labels...)
    end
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
    nothing
end
