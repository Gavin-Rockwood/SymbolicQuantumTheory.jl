function state_product(a,b)
    # Full overlap, plus partial contractions through explicit binary tensor products.
    if isbra(a) && isket(b)
        k=adjoint(a)
        if isequal(k.sig,b.sig); return overlap(k,b); end
        if b.op===:mul
            l,r=b.args
            isequal(k.sig,l.sig) && return overlap(k,l)*r
            isequal(k.sig,r.sig) && return overlap(k,r)*l
            if all(h->h in l.sig.left,k.sig.left) && isempty(intersect(k.sig.left,r.sig.left))
                return (a*l)*r
            elseif all(h->h in r.sig.left,k.sig.left) && isempty(intersect(k.sig.left,l.sig.left))
                return l*(a*r)
            end
        end
    end
    if a.op===:mul && isoperator(a) && isket(b)
        l,r=a.args
        if isket(l) && isbra(r)
            rb=r*b
            return rb isa QExpr && !islegacy_scalar(rb) ? l*rb : rb*l
        end
    end
    if isbra(a) && b.op===:mul && isoperator(b)
        l,r=b.args
        isket(l) && isbra(r) && isequal(adjoint(a).sig,l.sig) && return (a*l)*r
    end
    if a.op===:mul && b.op===:mul && isoperator(a) && isoperator(b)
        l,r=a.args; u,v=b.args
        if isket(l) && isbra(r) && isket(u) && isbra(v) && isequal(r.sig.right,u.sig.left)
            c=r*u
            c isa QExpr && !islegacy_scalar(c) || return c*(l*v)
        end
    end
    nothing
end
