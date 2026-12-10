"""An equation between parallel linear morphisms; it has no automatic orientation."""
struct AlgebraRelation
    left::QExpr
    right::QExpr
    label::Symbol
    function AlgebraRelation(left::QExpr,right::QExpr;label=:relation)
        ismorphism(left) && ismorphism(right) && left.sig==right.sig ||
            throw(ArgumentError("relation sides must be parallel morphisms in the same context"))
        require_linear(left)
        new(left,right,label)
    end
end

"""
    AlgebraPresentation(name; generators, dagger=false, selfadjoint=())

A free unital associative algebra over central Symbolics scalars, with its own
abstract carrier object (not a HilbertSpace). Use `with_relations` to declare
quotient relations. Neither declaration nor refinement installs rewrite rules.
"""
struct AlgebraPresentation
    id::UUID
    name::Symbol
    object::MapObject
    generators::NamedTuple
    relations::Tuple
end
function AlgebraPresentation(name::Symbol;generators,dagger=false,selfadjoint=())
    names=Tuple(generators)
    all(x->x isa Symbol,names) && allunique(names) || throw(ArgumentError("generator names must be unique symbols"))
    all(x->x in names,selfadjoint) || throw(ArgumentError("unknown self-adjoint generator"))
    ctx=MapContext(name;linear=true,dagger)
    object=MapObject(ctx,name)
    gs=NamedTuple{names}(map(n->morphism(n,object,object;selfadjoint=n in selfadjoint),names))
    AlgebraPresentation(uuid4(),name,object,gs,())
end
algebra_generators(p::AlgebraPresentation)=p.generators
function presentation_check(x::QExpr,p::AlgebraPresentation)
    ismorphism(x) && x.sig==MorphismSignature(p.object,p.object) ||
        throw(ArgumentError("expression belongs to another algebra/context"))
    if x.atom!==nothing
        any(g->isequal(g,x),values(p.generators)) || throw(ArgumentError("undeclared generator in presentation"))
    end
    for a in x.args
        a isa QExpr && presentation_check(a,p)
    end
    x
end
function with_relations(p::AlgebraPresentation,relations)
    rs=Tuple(relations)
    for r in rs
        r isa AlgebraRelation || throw(ArgumentError("expected AlgebraRelation"))
        presentation_check(r.left,p);presentation_check(r.right,p)
    end
    AlgebraPresentation(uuid4(),p.name,p.object,p.generators,(p.relations...,rs...))
end

# Work storage is call-local. No quantum expression type is replaced.
mutable struct MorphismWork
    steps::Int
    max_steps::Int
    max_terms::Int
    max_depth::Int
end
function morphism_work(max_steps,max_terms,max_depth)
    all(x->x isa Integer && !(x isa Bool) && 0<x<=typemax(Int),(max_steps,max_terms,max_depth)) ||
        throw(ArgumentError("normalization budgets must be positive integers"))
    MorphismWork(0,max_steps,max_terms,max_depth)
end
function morphism_tick!(w)
    w.steps+=1
    w.steps<=w.max_steps || throw(ArgumentError("morphism normalization exceeded max_steps"))
end
function morphism_insert!(poly,word,c,w)
    morphism_tick!(w)
    length(word)<=w.max_steps || throw(ArgumentError("morphism word exceeds work budget"))
    c=Symbolics.simplify(get(poly,word,0)+c)
    scalarzero(c) ? delete!(poly,word) : (poly[word]=c)
    length(poly)<=w.max_terms || throw(ArgumentError("morphism normalization exceeded max_terms"))
    poly
end
function morphism_poly_mul(a,b,w)
    out=Dict{Tuple,Any}()
    for (u,c) in a,(v,d) in b
        morphism_insert!(out,(u...,v...),c*d,w)
    end
    out
end
function morphism_polynomial(x,w,depth=0)
    morphism_tick!(w)
    depth<=w.max_depth || throw(ArgumentError("morphism traversal exceeded max_depth"))
    x.op===:zero && return Dict{Tuple,Any}()
    x.op===:identity && return Dict{Tuple,Any}(()=>1)
    if x.op===:scale
        return Dict{Tuple,Any}(word=>c*x.args[1] for (word,c) in morphism_polynomial(x.args[2],w,depth+1))
    elseif x.op===:add
        out=Dict{Tuple,Any}()
        for a in x.args,(word,c) in morphism_polynomial(a,w,depth+1)
            morphism_insert!(out,word,c,w)
        end
        return out
    elseif x.op===:mul
        return morphism_poly_mul(morphism_polynomial(x.args[1],w,depth+1),morphism_polynomial(x.args[2],w,depth+1),w)
    elseif x.op===:tensor
        combinations=Tuple{Tuple,Any}[((),1)]
        for factor in x.args
            next=Tuple{Tuple,Any}[]
            for (word,c) in morphism_polynomial(factor,w,depth+1), (previous,d) in combinations
                morphism_tick!(w)
                term=isempty(word) ? identitymap(domain(factor)) : foldl(compose,word)
                push!(next,((previous...,term),c*d))
                length(next)<=w.max_terms || throw(ArgumentError("tensor expansion exceeded max_terms"))
            end
            combinations=next
        end
        out=Dict{Tuple,Any}()
        for (factors,c) in combinations
            term=foldl(tensor,factors)
            morphism_insert!(out,term.op===:identity ? () : (term,),c,w)
        end
        return out
    elseif x.op===:power
        a,n=x.args
        n<=w.max_steps || throw(ArgumentError("power exceeds morphism work budget"))
        base=morphism_polynomial(a,w,depth+1);out=Dict{Tuple,Any}(()=>1)
        while n>0
            isodd(n) && (out=morphism_poly_mul(out,base,w))
            n=div(n,2)
            n>0 && (base=morphism_poly_mul(base,base,w))
        end
        return out
    end
    Dict{Tuple,Any}((x,)=>1)
end
function morphism_reconstruct(poly,sig,w)
    terms=QExpr[]
    for word in sort!(collect(keys(poly));by=word->repr(map(structuralkey,word)))
        c=Symbolics.simplify(poly[word]);scalarzero(c) && continue
        term=isempty(word) ? identitymap(sig.domain) : foldl(compose,word)
        term.sig==sig || throw(ArgumentError("normalization changed morphism endpoints"))
        push!(terms,scalarone(c) ? term : c*term)
    end
    isempty(terms) ? zerooperator(sig) : foldl(+,terms)
end

"""Scoped orientation of one defining relation, solved for a leading word."""
struct RelationRewrite
    relation::AlgebraRelation
    leading::QExpr
end
RelationRewrite(r::AlgebraRelation;leading::QExpr)=RelationRewrite(r,leading)
"""A scoped, explicitly trusted callback; not a proof of a defining relation."""
struct TrustedRewrite{F}
    callback::F
    provenance::Symbol
end
TrustedRewrite(f;provenance=:user_assumption)=TrustedRewrite(f,provenance)
struct CompiledRelationRewrite
    word::Tuple
    replacement::Tuple
    relation::AlgebraRelation
end
"""
    RewriteStrategy(presentation, rules...)

Select scoped relation orientations and/or explicitly trusted callbacks. Strategies
are immutable; they never change defining equations or install global rules.
"""
struct RewriteStrategy
    presentation::AlgebraPresentation
    rules::Tuple
    trusted::Tuple
    function RewriteStrategy(p::AlgebraPresentation,rules...)
        compiled=CompiledRelationRewrite[];trusted=TrustedRewrite[]
        for rule in rules
            if rule isa TrustedRewrite
                push!(trusted,rule);continue
            end
            rule isa RelationRewrite || throw(ArgumentError("expected RelationRewrite or TrustedRewrite"))
            any(r->r===rule.relation,p.relations) || throw(ArgumentError("rewrite must orient a declared relation of this presentation"))
            presentation_check(rule.leading,p)
            w=morphism_work(100000,10000,256)
            leading=morphism_polynomial(rule.leading,w)
            length(leading)==1 || throw(ArgumentError("leading expression must be one ordered word"))
            word,c=only(leading)
            !isempty(word) && scalarone(c) || throw(ArgumentError("leading word must be nonempty and have unit coefficient"))
            eq=morphism_polynomial(rule.relation.left-rule.relation.right,w)
            coefficient=get(eq,word,0)
            coefficient isa Number && !(coefficient isa Symbolics.Num) &&
                !(coefficient isa Complex{Symbolics.Num}) && isfinite(coefficient) && !scalarzero(coefficient) ||
                throw(ArgumentError("leading word needs a known nonzero numeric coefficient in the equation"))
            delete!(eq,word)
            replacement=Tuple(k=>(-v*exactinv(coefficient)) for (k,v) in eq)
            push!(compiled,CompiledRelationRewrite(word,replacement,rule.relation))
        end
        new(p,Tuple(compiled),Tuple(trusted))
    end
end
function morphism_reduce_word(word,sig,strategy,w,active,cache,depth)
    morphism_tick!(w)
    depth<=w.max_depth || throw(ArgumentError("morphism rewrite exceeded max_depth"))
    haskey(cache,word) && return cache[word]
    word in active && throw(ArgumentError("morphism rewrite cycle detected"))
    push!(active,word)
    replacement=nothing
    for r in strategy.rules
        morphism_tick!(w)
        length(word)<length(r.word) && continue
        for i in 1:length(word)-length(r.word)+1
            morphism_tick!(w)
            word[i:i+length(r.word)-1]==r.word || continue
            replacement=Dict{Tuple,Any}()
            for (middle,c) in r.replacement
                morphism_insert!(replacement,(word[1:i-1]...,middle...,word[i+length(r.word):end]...),c,w)
            end
            break
        end
        replacement===nothing || break
    end
    if replacement===nothing && !isempty(strategy.trusted)
        term=isempty(word) ? identitymap(sig.domain) : foldl(compose,word)
        for rule in strategy.trusted
            morphism_tick!(w)
            value=rule.callback(term)
            value===nothing && continue
            value isa QExpr && ismorphism(value) && value.sig==term.sig ||
                throw(ArgumentError("trusted rule changed morphism type/context"))
            presentation_check(value,strategy.presentation)
            candidate=morphism_polynomial(value,w)
            isequal(candidate,Dict{Tuple,Any}(word=>1)) && continue
            replacement=candidate;break
        end
    end
    out=Dict{Tuple,Any}()
    if replacement===nothing
        out[word]=1
    else
        for (next,c) in replacement
            for (v,d) in morphism_reduce_word(next,sig,strategy,w,active,cache,depth+1)
                morphism_insert!(out,v,c*d,w)
            end
        end
    end
    delete!(active,word);cache[word]=out
    out
end
# Functorial tensor composition in the chosen strict monoidal convention.
function morphism_structural(x,w,depth=0)
    morphism_tick!(w)
    depth<=w.max_depth || throw(ArgumentError("structural normalization exceeded max_depth"))
    isempty(x.args) && return x
    args=map(a->a isa QExpr ? morphism_structural(a,w,depth+1) : a,x.args)
    y=TI.maketerm(QExpr,TI.operation(x),args,nothing)
    if y.op===:mul && all(a->a.op===:tensor,y.args)
        a,b=y.args
        if length(a.args)==length(b.args) && all(domain(f)==codomain(g) for (f,g) in zip(a.args,b.args))
            return foldl(tensor,Tuple(compose(f,g) for (f,g) in zip(a.args,b.args)))
        end
    end
    y
end
function morphism_normalform(x;strategy=nothing,max_steps=100000,max_terms=10000,max_depth=256)
    w=morphism_work(max_steps,max_terms,max_depth)
    strategy===nothing || (strategy isa RewriteStrategy ? presentation_check(x,strategy.presentation) :
        throw(ArgumentError("strategy must be a RewriteStrategy")))
    x=morphism_structural(x,w)
    poly=morphism_polynomial(x,w)
    if strategy!==nothing
        out=Dict{Tuple,Any}();cache=Dict{Tuple,Dict{Tuple,Any}}();active=Set{Tuple}()
        for (word,c) in poly
            for (v,d) in morphism_reduce_word(word,x.sig,strategy,w,active,cache,0)
                morphism_insert!(out,v,c*d,w)
            end
        end
        poly=out
    end
    morphism_reconstruct(poly,x.sig,w)
end
