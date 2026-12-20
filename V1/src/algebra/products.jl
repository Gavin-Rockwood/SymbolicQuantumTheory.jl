function cheap_normalize(x::QExpr)
    x.op===:mul || return x
    a,b=x.args
    (a.op===:scale || b.op===:scale) && declared_product(a,b) && return x
    a.op===:scale && return a.args[1]*(a.args[2]*b)
    b.op===:scale && return b.args[1]*(a*b.args[2])
    central=central_product(a,b)
    central===nothing || return central
    contraction=state_product(a,b)
    contraction===nothing || return contraction
    x
end
function collect_product_powers(a::QExpr,b::QExpr)
    isendo(a) && isendo(b) || return nothing
    base_a,n = a.op === :power ? a.args : (a,1)
    base_b,m = b.op === :power ? b.args : (b,1)
    isequal(base_a,base_b) && return base_a^(n+m)
    # Only reassociate when adjacent equal bases can actually be collected.
    if a.op === :mul
        merged = collect_product_powers(a.args[2],b)
        merged === nothing || return a.args[1]*merged
    end
    if b.op === :mul
        merged = collect_product_powers(a,b.args[1])
        merged === nothing || return merged*b.args[2]
    end
    nothing
end

function constructor_normalize(x::QExpr)
    ismorphism(x) && return x
    y=cheap_normalize(x)
    y isa QExpr || return y
    for h in scope(y), r in default_rules(algebra(h)).constructor_rules
        z=r(y)
        z===nothing || return validate_replacement(y,z)
    end
    if y.op === :mul
        collected = collect_product_powers(y.args...)
        collected === nothing || return collected
    end
    y
end

function builtin_product(a,b)
    (a isa QExpr && b isa QExpr) || return nothing
    inverse=exponential_inverse_product(a,b)
    inverse===nothing || return inverse
    if isbra(a) && isoperator(b)
        action=eigen_action(adjoint(b),adjoint(a))
        action===nothing || return adjoint(action)
    end
    action=eigen_action(a,b)
    action===nothing || return action
    if isoperator(a) && isket(b) && b.op===:mul && all(isket,b.args)
        l,r=b.args
        if all(h->h in l.sig.left,a.sig.right) && isempty(intersect(scope(a),scope(r)))
            return (a*l)*r
        elseif all(h->h in r.sig.left,a.sig.right) && isempty(intersect(scope(a),scope(l)))
            return l*(a*r)
        end
    end
    # Disjoint factors commute into a deterministic structural order without reassociation.
    if isoperator(a) && isoperator(b) && isempty(intersect(scope(a),scope(b))) && structuralkey(a)>structuralkey(b)
        return b*a
    end
    nothing
end
const BUILTIN_SIMPLIFY_RULES=(SymbolicUtils.@rule((~a * ~b) => builtin_product(~a,~b)),)

