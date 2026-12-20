# Local typed-map identities. No polynomial expansion or word collection occurs
# here; expand supplies those operations explicitly.
function morphism_structural_reduction(x)
    if x.op===:mul
        reduced=exponential_inverse_product(x.args...)
        reduced===nothing || return reduced
    end
    if x.op===:mul && all(a->a.op===:tensor,x.args)
        a,b=x.args
        if length(a.args)==length(b.args) && all(domain(f)==codomain(g) for (f,g) in zip(a.args,b.args))
            return foldl(tensor,Tuple(compose(f,g) for (f,g) in zip(a.args,b.args)))
        end
    end
    nothing
end

# Match only a complete existing monomial, never distribute a sum or search
# across neighboring subtrees. Bound the temporary word by the rule's length.
function simplification_word(x,limit)
    limit<0 && return nothing
    x.op===:identity && return ()
    if x.op===:mul
        left=simplification_word(x.args[1],limit)
        left===nothing && return nothing
        right=simplification_word(x.args[2],limit-length(left))
        right===nothing && return nothing
        return (left...,right...)
    elseif x.op===:power
        base,n=x.args
        n>limit && return nothing
        word=simplification_word(base,limit)
        word===nothing && return nothing
        length(word)*n<=limit || return nothing
        return Tuple(v for _ in 1:n for v in word)
    elseif x.op in (:add,:scale,:zero,:tensor)
        return nothing
    end
    limit>=1 ? (x,) : nothing
end

function simplify_relation(x,r::CompiledRelationRewrite)
    simplification_word(x,length(r.word))==r.word || return nothing
    terms=map(r.replacement) do pair
        word,c=pair
        term=isempty(word) ? identitymap(domain(x)) : foldl(compose,word)
        c*term
    end
    isempty(terms) ? zerooperator(x.sig) : foldl(+,terms)
end

function morphism_simplification_rules(strategy)
    strategy===nothing && return (morphism_structural_reduction,)
    relation_rules=Tuple(x->simplify_relation(x,r) for r in strategy.rules)
    trusted_rules=Tuple(x->begin
        value=r.callback(x)
        value===nothing && return nothing
        value isa QExpr && ismorphism(value) && value.sig==x.sig ||
            throw(ArgumentError("trusted rule changed morphism type/context"))
        presentation_check(value,strategy.presentation)
    end for r in strategy.trusted)
    (morphism_structural_reduction,relation_rules...,trusted_rules...)
end
