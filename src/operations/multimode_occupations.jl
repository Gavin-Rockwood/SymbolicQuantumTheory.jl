# Tuple-valued extension of the same ladder/function representation. Coordinates
# are bound by tuple position; rebinding into a normal-form context is simultaneous.
occupation_tuple(n::QExpr)=(n,)
occupation_tuple(ns::Tuple)=ns
occupation_coordinates(ns)=ntuple(i->i==1 ? OCCUPATION_COORDINATE :
    Symbolics.variable(Symbol(string(OCCUPATION_COORDINATE),"mode",i)),length(ns))
function occupation_numbers(ns::Tuple)
    isempty(ns) && throw(ArgumentError("supply at least one number operator"))
    foreach(occupation_number,ns)
    length(unique(ns))==length(ns) || throw(ArgumentError("number operators must be distinct"))
    ns
end
function rebuild_occupation(ns::Tuple,expression::Number)
    occupation_numbers(ns)
    length(ns)==1 && return rebuild_occupation(only(ns),expression)
    f=occupation_clean(expression)
    occupation_finite(f) || throw(ArgumentError("occupation function contains a known pole"))
    full=normalform_space(ns,nothing)
    coordinates=occupation_coordinates(ns)
    all(c->!any(v->isequal(v,c),Symbolics.get_variables(f)),coordinates) && return f*identityoperator(full)
    raw(:occupation,(ns,f),Signature(full,full))
end
function occupation_function(ns::Tuple,f::Function)
    occupation_numbers(ns)
    value=f(occupation_coordinates(ns)...)
    value isa Number || throw(ArgumentError("occupation callback must return a scalar"))
    rebuild_occupation(ns,value)
end
function occupation_function(ns::Tuple,variables::Tuple,expression::Number)
    occupation_numbers(ns)
    length(ns)==length(variables) && allunique(variables) || throw(ArgumentError("one distinct coordinate per mode is required"))
    for v in variables
        u=SymbolicUtils.unwrap(v)
        v isa Symbolics.Num && !SymbolicUtils.isconst(u) && !TI.iscall(u) || throw(ArgumentError("coordinates must be atomic real variables"))
    end
    rebuild_occupation(ns,Symbolics.substitute(expression,Dict(zip(variables,occupation_coordinates(ns)))))
end
function occupation_shift(f,k::Tuple)
    cs=occupation_coordinates(k)
    occupation_clean(Symbolics.substitute(f,Dict(cs[i]=>cs[i]+k[i] for i in eachindex(k))))
end
function occupation_value(f,levels::Tuple)
    value=occupation_clean(Symbolics.substitute(f,Dict(zip(occupation_coordinates(levels),levels))))
    occupation_finite(value) || throw(ArgumentError("occupation function has a pole at $levels"))
    value
end
function occupation_rebind(x,ns)
    source=occupation_tuple(x.args[1])
    target=occupation_coordinates(ns)
    mapping=Dict(occupation_coordinates(source)[i]=>target[findfirst(==(source[i]),ns)] for i in eachindex(source))
    occupation_clean(Symbolics.substitute(x.args[2],mapping))
end
function occupation_generators(x::QExpr)
    x.op===:occupation && return collect(occupation_tuple(x.args[1]))
    isgen(x) && x.atom.name in (:a,:adag,:n) && x.atom.data.label===nothing &&
        algebra(x.atom.data.space).product_rule in (boson_product,canonical_product) &&
        return [generator(x.atom.data.space,:n)]
    unique(vcat(QExpr[],(occupation_generators(a) for a in x.args if a isa QExpr)...))
end
mutable struct MultiOccupationContext
    number::Tuple
    steps::Int
    max_steps::Int
    max_terms::Int
    max_depth::Int
end
function occupation_context(ns::Tuple;max_steps=100000,max_terms=10000,max_depth=256)
    occupation_numbers(ns)
    occupation_context(first(ns);max_steps,max_terms,max_depth) # shared validation
    MultiOccupationContext(ns,0,max_steps,max_terms,max_depth)
end
function occupation_multiply(a,b,ctx::MultiOccupationContext,depth)
    out=Dict{Tuple,Any}(); cs=occupation_coordinates(ctx.number)
    for (k,f) in a,(l,g) in b
        occupation_tick!(ctx,depth)
        contraction=prod(Symbolics.substitute(occupation_product_factor(k[i],l[i]),
            Dict(OCCUPATION_COORDINATE=>cs[i])) for i in eachindex(k))
        occupation_add!(out,map(+,k,l),contraction*occupation_shift(f,l)*g,ctx)
    end
    out
end
function occupation_terms(x::QExpr,ctx::MultiOccupationContext,depth=0)
    occupation_tick!(ctx,depth)
    ns=ctx.number; cs=occupation_coordinates(ns); z=map(_->0,ns)
    x.op in (:identity,:globalidentity) && return Dict{Tuple,Any}(z=>1)
    x.op===:zero && return Dict{Tuple,Any}()
    if isgen(x) && x.atom.data.label===nothing
        i=findfirst(n->n.atom.data.space==x.atom.data.space,ns)
        if i!==nothing
            x.atom.name===:n && return Dict{Tuple,Any}(z=>cs[i])
            x.atom.name in (:a,:adag) && return Dict{Tuple,Any}(ntuple(j->i==j ? (x.atom.name===:a ? -1 : 1) : 0,length(ns))=>1)
        end
    elseif x.op===:occupation
        all(n->n in ns,occupation_tuple(x.args[1])) || throw(ArgumentError("missing occupation mode"))
        return Dict{Tuple,Any}(z=>occupation_rebind(x,ns))
    elseif x.op===:scale
        return Dict(k=>occupation_clean(x.args[1]*v) for (k,v) in occupation_terms(x.args[2],ctx,depth+1))
    elseif x.op===:add
        out=Dict{Tuple,Any}()
        for a in x.args,(k,v) in occupation_terms(a,ctx,depth+1); occupation_add!(out,k,v,ctx); end
        return out
    elseif x.op===:mul
        return occupation_multiply(occupation_terms(x.args[1],ctx,depth+1),occupation_terms(x.args[2],ctx,depth+1),ctx,depth+1)
    elseif x.op===:power && x.args[2]>=0
        base=occupation_terms(x.args[1],ctx,depth+1); out=Dict{Tuple,Any}(z=>1)
        for _ in 1:x.args[2]; out=occupation_multiply(out,base,ctx,depth+1); end
        return out
    elseif x.op===:exp
        base=occupation_terms(only(x.args),ctx,depth+1)
        all(k->all(iszero,k),keys(base)) && return Dict{Tuple,Any}(z=>exp(get(base,z,0)))
    end
    throw(ArgumentError("occupation normalization requires bosonic ladder/function terms; unsupported $(x.op)"))
end
function occupation_reconstruct(terms,ns::Tuple,full)
    out=zerooperator(full)
    for k in sort!(collect(keys(terms)))
        ladder=nothing
        for i in eachindex(ns)
            k[i]==0 && continue
            factor=generator(ns[i].atom.data.space,k[i]>0 ? :adag : :a)^abs(k[i])
            ladder=ladder===nothing ? factor : ladder*factor
        end
        f=rebuild_occupation(ns,terms[k])
        term=if ladder===nothing
            f
        elseif f.op===:identity
            ladder
        elseif f.op===:scale && f.args[2].op===:identity
            f.args[1]*ladder
        else
            ladder*f
        end
        missing=setdiff(full,term.sig.left)
        isempty(missing) || (term=term*identityoperator(missing))
        out+=term
    end
    out
end
function occupation_diagonal(x::QExpr,ns::Tuple;kwargs...)
    normalform_space((x,ns...),x.sig.left)
    terms=occupation_terms(x,occupation_context(ns;kwargs...))
    z=map(_->0,ns)
    occupation_reconstruct(Dict(z=>get(terms,z,0)),ns,x.sig.left)
end
