# Exact sparse transition algebra: bosonic ladder shifts plus Pauli matrix units.
# Spin labels are excitation numbers 0 (sz=-1) and 1 (sz=+1), not truncation indices.
function transition_spin(z)
    isgen(z) && z.atom.name===:sz && owns_generator(z,pauli_product) ||
        throw(ArgumentError("spins must be Pauli sz generators"))
    z
end
function transition_modes(occupations,spins)
    ns=occupation_tuple(occupations); zs=occupation_tuple(spins)
    isempty(ns) || occupation_numbers(ns)
    foreach(transition_spin,zs)
    allunique(zs) || throw(ArgumentError("spin generators must be distinct"))
    (ns,zs)
end
function transition_spin_nodes(full)
    Tuple(generator(h,:sz) for h in full if algebra(h).product_rule===pauli_product)
end
mutable struct TransitionContext
    occupations::Tuple
    spins::Tuple
    steps::Int
    max_steps::Int
    max_terms::Int
    max_depth::Int
end
function transition_context(ns,zs;max_steps=100000,max_terms=10000,max_depth=256)
    ns,zs=transition_modes(ns,zs)
    all(v->v isa Integer && !(v isa Bool) && v>0,(max_steps,max_terms,max_depth)) || throw(ArgumentError("transition budgets must be positive integers"))
    TransitionContext(ns,zs,0,max_steps,max_terms,max_depth)
end
transition_zero_shift(ctx)=map(_->0,ctx.occupations)
function transition_spin_states(ctx)
    big(2)^length(ctx.spins)<=ctx.max_terms || throw(ArgumentError("spin transition basis exceeds max_terms"))
    Tuple(Tuple(v) for v in Iterators.product(ntuple(_->(0,1),length(ctx.spins))...))
end
function transition_identity(ctx)
    k=transition_zero_shift(ctx)
    Dict{Tuple,Any}((k,s,s)=>1 for s in transition_spin_states(ctx))
end
function transition_add!(out,key,c,ctx)
    occupation_add!(out,key,c,ctx)
end
function transition_multiply(a,b,ctx,depth)
    out=Dict{Tuple,Any}();cs=occupation_coordinates(ctx.occupations)
    for ((k,froma,toa),f) in a,((l,fromb,tob),g) in b
        occupation_tick!(ctx,depth)
        froma==tob || continue
        factor=prod((Symbolics.substitute(occupation_product_factor(k[i],l[i]),Dict(OCCUPATION_COORDINATE=>cs[i])) for i in eachindex(k));init=1)
        shifted=isempty(l) ? f : occupation_shift(f,l)
        transition_add!(out,(map(+,k,l),fromb,toa),factor*shifted*g,ctx)
    end
    out
end
function transition_terms(x::QExpr,ctx::TransitionContext,depth=0)
    occupation_tick!(ctx,depth)
    z=transition_zero_shift(ctx);cs=occupation_coordinates(ctx.occupations)
    x.op in (:identity,:globalidentity) && return transition_identity(ctx)
    x.op===:zero && return Dict{Tuple,Any}()
    if isgen(x) && x.atom.data.label===nothing
        i=findfirst(n->n.atom.data.space==x.atom.data.space,ctx.occupations)
        if i!==nothing && x.atom.name in (:a,:adag,:n)
            k=x.atom.name===:n ? z : Base.setindex(z,x.atom.name===:a ? -1 : 1,i)
            return Dict{Tuple,Any}((k,s,s)=>(x.atom.name===:n ? cs[i] : 1) for s in transition_spin_states(ctx))
        end
        j=findfirst(n->n.atom.data.space==x.atom.data.space,ctx.spins)
        if j!==nothing && x.atom.name in (:sx,:sy,:sz)
            out=Dict{Tuple,Any}()
            for source in transition_spin_states(ctx)
                target=x.atom.name===:sz ? source : Base.setindex(source,1-source[j],j)
                c=x.atom.name===:sz ? 2source[j]-1 : x.atom.name===:sy ? im*(2source[j]-1) : 1
                out[(z,source,target)]=c
            end
            return out
        end
    elseif x.op===:occupation
        all(n->n in ctx.occupations,occupation_tuple(x.args[1])) || throw(ArgumentError("occupation function uses an undeclared mode"))
        f=occupation_rebind(x,ctx.occupations)
        return Dict{Tuple,Any}((z,s,s)=>f for s in transition_spin_states(ctx))
    elseif x.op===:scale
        return Dict(key=>occupation_clean(x.args[1]*v) for (key,v) in transition_terms(x.args[2],ctx,depth+1))
    elseif x.op===:add
        out=Dict{Tuple,Any}()
        for a in x.args,(key,v) in transition_terms(a,ctx,depth+1);transition_add!(out,key,v,ctx);end
        return out
    elseif x.op===:mul
        return transition_multiply(transition_terms(x.args[1],ctx,depth+1),transition_terms(x.args[2],ctx,depth+1),ctx,depth+1)
    elseif x.op===:power && x.args[2]>=0
        base=transition_terms(x.args[1],ctx,depth+1);out=transition_identity(ctx)
        for _ in 1:x.args[2];out=transition_multiply(out,base,ctx,depth+1);end
        return out
    elseif x.op===:exp
        base=transition_terms(only(x.args),ctx,depth+1)
        all(key->all(iszero,key[1]) && key[2]==key[3],keys(base)) || throw(ArgumentError("only diagonal exponentials are supported in transition normal form"))
        return Dict{Tuple,Any}((z,s,s)=>exp(get(base,(z,s,s),0)) for s in transition_spin_states(ctx))
    end
    throw(ArgumentError("transition algebra requires declared bosonic ladders and Pauli spins; unsupported $(x.op)"))
end
function transition_pauli_components(source,target)
    source==target && return ((0,1//2),(3,(2source-1)//2))
    ((1,1//2),(2,(target-source)*im*(1//2)))
end
function transition_reconstruct(terms,ctx,full)
    # Recombine matrix units into a unique Pauli basis, avoiding artificial
    # projector/identity clutter and collecting diagonal spin coefficients.
    coefficients=Dict{Tuple,Any}()
    for ((k,source,target),value) in terms
        options=map(transition_pauli_components,source,target)
        for choices in Iterators.product(options...)
            codes=Tuple(first(c) for c in choices)
            c=value*prod((last(v) for v in choices);init=1)
            transition_add!(coefficients,(k,codes),c,ctx)
        end
    end
    result=zerooperator(full)
    for ((k,codes),value) in sort!(collect(coefficients);by=first)
        occupation_zero(value) && continue
        factors=QExpr[]
        for i in eachindex(k)
            k[i]==0 || push!(factors,generator(ctx.occupations[i].atom.data.space,k[i]>0 ? :adag : :a)^abs(k[i]))
        end
        for i in eachindex(codes)
            codes[i]==0 || push!(factors,generator(ctx.spins[i].atom.data.space,(:sx,:sy,:sz)[codes[i]]))
        end
        f=isempty(ctx.occupations) ? value*identityoperator(full) : rebuild_occupation(ctx.occupations,value)
        term=if isempty(factors)
            f
        else
            word=foldl(*,factors)
            f.op===:identity ? word : f.op===:scale && f.args[2].op===:identity ? f.args[1]*word : word*f
        end
        missing=setdiff(full,term.sig.left)
        isempty(missing) || (term=term*identityoperator(missing))
        result+=term
    end
    result
end
function transition_normalform(x,ns,zs,full;kwargs...)
    ctx=transition_context(ns,zs;kwargs...)
    transition_reconstruct(transition_terms(x,ctx),ctx,full)
end
