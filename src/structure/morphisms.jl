ismorphism(x::QExpr)=x.sig isa MorphismSignature
function domain(x::QExpr)
    ismorphism(x) || throw(ArgumentError("domain is defined for typed morphisms; use signature for legacy operators"))
    x.sig.domain
end
function codomain(x::QExpr)
    ismorphism(x) || throw(ArgumentError("codomain is defined for typed morphisms"))
    x.sig.codomain
end
mapcontext(x::QExpr)=ismorphism(x) ? domain(x).context : ordinary_tensor_context()
mapcontext(x::MapObject)=x.context
function require_linear(x::QExpr)
    mapcontext(x).linear || throw(ArgumentError("context $(mapcontext(x).name) has no linear structure"))
end
function morphism(name::Symbol,source::MapObject,target::MapObject;selfadjoint=false)
    sig=MorphismSignature(source,target)
    selfadjoint && !(source==target && source.context.dagger) &&
        throw(ArgumentError("self-adjoint declaration requires an endomorphism in a dagger context"))
    raw(:atom,(),sig;atom=QAtomic(:morphism,uuid4(),name,(selfadjoint=selfadjoint,)))
end
identitymap(a::MapObject)=raw(:identity,(),MorphismSignature(a,a))
function zeromap(source::MapObject,target::MapObject)
    sig=MorphismSignature(source,target)
    source.context.linear || throw(ArgumentError("zero map requires a linear context"))
    raw(:zero,(),sig)
end
zerooperator(sig::MorphismSignature)=zeromap(sig.domain,sig.codomain)
function compose(f::QExpr,g::QExpr)
    ismorphism(f) && ismorphism(g) || throw(ArgumentError("compose requires typed morphisms; use * for legacy quantum operators"))
    domain(f)==codomain(g) || throw(ArgumentError("composition requires domain(left) == codomain(right), including context"))
    sig=MorphismSignature(domain(g),codomain(f))
    f.op===:identity && return g
    g.op===:identity && return f
    (f.op===:zero || g.op===:zero) && return zerooperator(sig)
    f.op===:scale && return f.args[1]*compose(f.args[2],g)
    g.op===:scale && return g.args[1]*compose(f,g.args[2])
    raw(:mul,(f,g),sig)
end
function morphism_add(a::QExpr,b::QExpr)
    ismorphism(a) && ismorphism(b) || throw(ArgumentError("cannot mix legacy operators and abstract morphisms"))
    a.sig==b.sig || throw(ArgumentError("addition requires parallel morphisms in the same context"))
    require_linear(a)
    a.op===:zero && return b
    b.op===:zero && return a
    terms=((a.op===:add ? a.args : (a,))...,(b.op===:add ? b.args : (b,))...)
    coeff=Dict{QExpr,Any}()
    for t in terms
        c,base=t.op===:scale ? t.args : (1,t)
        coeff[base]=Symbolics.simplify(get(coeff,base,0)+c)
    end
    out=Tuple(coeff[t]*t for t in sort!(collect(keys(coeff));by=structuralkey) if !scalarzero(coeff[t]))
    isempty(out) ? zerooperator(a.sig) : length(out)==1 ? only(out) : raw(:add,out,a.sig)
end
function morphism_scale(c,x)
    require_linear(x)
    scalarzero(c) && return zerooperator(x.sig)
    scalarone(c) && return x
    x.op===:zero && return x
    x.op===:scale && return morphism_scale(c*x.args[1],x.args[2])
    raw(:scale,(c,x),x.sig)
end
function morphism_scalar_add(x,c)
    require_linear(x)
    scalarzero(c) && return x
    isendo(x) || throw(ArgumentError("scalar addition requires an endomorphism"))
    x+c*identitymap(domain(x))
end
function morphism_adjoint(x)
    mapcontext(x).dagger || throw(ArgumentError("context has no dagger structure"))
    x.op===:adjoint && return only(x.args)
    x.op===:identity && return x
    x.op===:zero && return zeromap(codomain(x),domain(x))
    x.op===:scale && return conj(x.args[1])*adjoint(x.args[2])
    x.op===:add && return foldl(+,(adjoint(a) for a in x.args))
    x.op===:mul && return adjoint(x.args[2])*adjoint(x.args[1])
    x.op===:tensor && return foldl(tensor,map(adjoint,x.args))
    x.op===:power && return adjoint(x.args[1])^x.args[2]
    x.op===:exp && return exp(adjoint(only(x.args)))
    x.atom!==nothing && x.atom.data.selfadjoint && return x
    raw(:adjoint,(x,),MorphismSignature(codomain(x),domain(x)))
end
function morphism_power(x,n)
    isendo(x) || throw(ArgumentError("powers require an endomorphism"))
    n>=0 || throw(ArgumentError("inverse morphisms require an explicit inverse witness; unsupported"))
    n==0 && return identitymap(domain(x))
    n==1 && return x
    x.op in (:identity,:zero) && return x
    raw(:power,(x,n),x.sig)
end
function tensor(f::QExpr,g::QExpr,rest::QExpr...)
    ismorphism(f) && ismorphism(g) || throw(ArgumentError("tensor requires typed morphisms"))
    check_tensor_exchange(f);check_tensor_exchange(g)
    source=tensor(domain(f),domain(g));target=tensor(codomain(f),codomain(g))
    factors=((f.op===:tensor ? f.args : (f,))...,(g.op===:tensor ? g.args : (g,))...)
    # Strict unit convention: identity on the tensor unit is omitted.
    factors=filter(x->!(x.op===:identity && domain(x)==tensorunit(mapcontext(x))),factors)
    result=isempty(factors) ? identitymap(source) : length(factors)==1 ? only(factors) :
        all(x->x.op===:identity,factors) ? identitymap(source) :
        raw(:tensor,factors,MorphismSignature(source,target))
    isempty(rest) ? result : foldl(tensor,rest;init=result)
end
function morphism_scope(x)
    out=Set{MapObject}((domain(x),codomain(x)))
    for a in x.args
        a isa QExpr && ismorphism(a) && union!(out,morphism_scope(a))
    end
    Tuple(sort!(collect(out);by=x->repr((x.context.id,x.key))))
end
function morphism_substitute(x,replacements)
    if haskey(replacements,x)
        y=replacements[x]
        y isa QExpr && ismorphism(y) && y.sig==x.sig ||
            throw(ArgumentError("morphism substitution must preserve endpoints and context"))
        return y
    end
    isempty(x.args) && return x
    args=map(x.args) do a
        value=substitute(a,replacements)
        a isa Number && !(value isa Number) && throw(ArgumentError("central scalar substitution must remain scalar"))
        value
    end
    TI.maketerm(QExpr,TI.operation(x),args,nothing)
end
function morphism_text(x,latex;context=IOContext(devnull),aliases=Dict())
    leaf(v)=math_leaf(v,latex;context,aliases)
    x.op===:atom && return leaf(x.atom.name)
    x.op===:identity && return latex ? "\\mathrm{id}_{"*leaf(domain(x).name)*"}" : "id_"*string(domain(x).name)
    x.op===:zero && return "0"
    x.op===:scale && return "("*leaf(x.args[1])*") "*(x.args[2].op===:add ? "("*leaf(x.args[2])*")" : leaf(x.args[2]))
    x.op===:add && return join(map(leaf,x.args)," + ")
    x.op===:mul && return "("*leaf(x.args[1])*(latex ? " \\, " : " * ")*leaf(x.args[2])*")"
    x.op===:tensor && return join(map(leaf,x.args),latex ? " \\otimes " : " ⊗ ")
    x.op===:exp && return latex ? "\\exp\\!\\left("*leaf(only(x.args))*"\\right)" : "exp("*leaf(only(x.args))*")"
    x.op===:adjoint && return "("*leaf(only(x.args))*")"*(latex ? "^{\\dagger}" : "†")
    x.op===:power && return "("*leaf(x.args[1])*")"*(latex ? "^{"*string(x.args[2])*"}" : "^"*string(x.args[2]))
    error("unsupported morphism display")
end
