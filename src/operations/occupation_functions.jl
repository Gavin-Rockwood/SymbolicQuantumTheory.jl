# A private bound coordinate. Public callbacks receive it; it is never a physical
# parameter. Reconstruction and substitution keep this binding intact.
const OCCUPATION_COORDINATE = Symbolics.variable(gensym(:occupation))

function occupation_number(n)
    isgen(n) && n.atom.name===:n && n.atom.data.label===nothing &&
        algebra(n.atom.data.space).product_rule in (boson_product,canonical_product) ||
        throw(ArgumentError("expected an unlabeled bosonic number generator"))
    n
end
occupation_clean(x::Complex)=occupation_clean(real(x))+im*occupation_clean(imag(x))
occupation_clean(x)=Symbolics.simplify(Symbolics.simplify_fractions(Symbolics.expand(x)))
occupation_zero(x)=scalarzero(occupation_clean(x))
occupation_shift(f,k)=occupation_clean(Symbolics.substitute(f,Dict(OCCUPATION_COORDINATE=>OCCUPATION_COORDINATE+k)))

function occupation_depends(x)
    isequal(x,OCCUPATION_COORDINATE) && return true
    x isa Complex && return occupation_depends(real(x)) || occupation_depends(imag(x))
    u=SymbolicUtils.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic && TI.iscall(u) && any(occupation_depends,TI.arguments(u))
end
function occupation_finite(x)
    x isa Complex && return occupation_finite(real(x)) && occupation_finite(imag(x))
    u=SymbolicUtils.unwrap(x)
    if u isa SymbolicUtils.BasicSymbolic
        SymbolicUtils.isconst(u) && return occupation_finite(SymbolicUtils.unwrap_const(u))
        return !TI.iscall(u) || all(occupation_finite,TI.arguments(u))
    end
    !(u isa Number) || isfinite(u)
end
function occupation_value(f,n)
    value=occupation_clean(Symbolics.substitute(f,Dict(OCCUPATION_COORDINATE=>n)))
    occupation_finite(value) || throw(ArgumentError("occupation function has a pole at occupation $n"))
    value
end
function rebuild_occupation(n::QExpr,expression::Number)
    occupation_number(n)
    f=occupation_clean(expression)
    occupation_finite(f) || throw(ArgumentError("occupation function contains a known pole"))
    # Constant functions reduce to scalar identities, preserving the space.
    !occupation_depends(f) &&
        return f*identityoperator(n.sig.left)
    raw(:occupation,(n,f),n.sig)
end

"""
    occupation_function(n, f)
    occupation_function(n, variable, expression)
    occupation_function((n1,n2,...), (ν1,ν2,...) -> expression)

Construct f(n) for an unlabeled bosonic number operator, or f(n₁,…,nₘ)
for a tuple of distinct number operators. `f` is a callback on a
bound real symbolic coordinate, e.g. `occupation_function(o.n, ν -> 1/(ω+K*ν))`.
Functions and their inverses are formal, conditional on their domains. Explicit
normalization shifts them across ladder operators without commuting them.
"""
function occupation_function(n::QExpr,f::Function)
    occupation_number(n)
    value=f(OCCUPATION_COORDINATE)
    value isa Number || throw(ArgumentError("occupation function callback must return a scalar expression"))
    rebuild_occupation(n,value)
end
function occupation_function(n::QExpr,variable::Symbolics.Num,expression::Number)
    u=SymbolicUtils.unwrap(variable)
    !SymbolicUtils.isconst(u) && !TI.iscall(u) || throw(ArgumentError("occupation variable must be atomic"))
    rebuild_occupation(n,Symbolics.substitute(expression,Dict(variable=>OCCUPATION_COORDINATE)))
end

function occupation_nodes(x::QExpr)
    x.op===:occupation && return collect(occupation_tuple(x.args[1]))
    unique(vcat(QExpr[],(occupation_nodes(a) for a in x.args if a isa QExpr)...))
end

mutable struct OccupationContext
    number::QExpr
    steps::Int
    max_steps::Int
    max_terms::Int
    max_depth::Int
end
function occupation_tick!(ctx,depth)
    ctx.steps+=1
    ctx.steps<=ctx.max_steps && depth<=ctx.max_depth ||
        throw(ArgumentError("occupation normalization exceeded expansion budget"))
end
function occupation_add!(out,k,v,ctx)
    c=occupation_clean(get(out,k,0)+v)
    occupation_zero(c) ? delete!(out,k) : (out[k]=c)
    length(out)<=ctx.max_terms || throw(ArgumentError("occupation normalization exceeded max_terms"))
    out
end
# L_k = adag^k for k>=0 and a^(-k) otherwise. L_k*L_l = L_(k+l)*c(n).
function occupation_product_factor(k,l)
    n=OCCUPATION_COORDINATE
    if k>0 && l<0
        return prod((n+min(k+l,0)-j for j in 0:min(k,-l)-1);init=1)
    elseif k<0 && l>0
        return prod((n+max(k+l,0)+j for j in 1:min(-k,l));init=1)
    end
    1
end
function occupation_multiply(a,b,ctx,depth)
    out=Dict{Int,Any}()
    for (k,f) in a,(l,g) in b
        occupation_tick!(ctx,depth)
        occupation_add!(out,k+l,occupation_product_factor(k,l)*occupation_shift(f,l)*g,ctx)
    end
    out
end
function occupation_terms(x::QExpr,ctx,depth=0)
    occupation_tick!(ctx,depth)
    n=ctx.number; ν=OCCUPATION_COORDINATE
    x.op in (:identity,:globalidentity) && return Dict{Int,Any}(0=>1)
    x.op===:zero && return Dict{Int,Any}()
    if isgen(x) && x.atom.data.space==n.atom.data.space && x.atom.data.label===nothing
        x.atom.name===:n && return Dict{Int,Any}(0=>ν)
        x.atom.name===:a && return Dict{Int,Any}(-1=>1)
        x.atom.name===:adag && return Dict{Int,Any}(1=>1)
    elseif x.op===:occupation && x.args[1]==n
        return Dict{Int,Any}(0=>x.args[2])
    elseif x.op===:scale
        return Dict(k=>occupation_clean(x.args[1]*v) for (k,v) in occupation_terms(x.args[2],ctx,depth+1))
    elseif x.op===:add
        out=Dict{Int,Any}()
        for a in x.args,(k,v) in occupation_terms(a,ctx,depth+1)
            occupation_add!(out,k,v,ctx)
        end
        return out
    elseif x.op===:mul
        return occupation_multiply(occupation_terms(x.args[1],ctx,depth+1),occupation_terms(x.args[2],ctx,depth+1),ctx,depth+1)
    elseif x.op===:power && x.args[2]>=0
        base=occupation_terms(x.args[1],ctx,depth+1)
        out=Dict{Int,Any}(0=>1)
        for _ in 1:x.args[2]
            out=occupation_multiply(out,base,ctx,depth+1)
        end
        return out
    elseif x.op===:exp
        base=occupation_terms(only(x.args),ctx,depth+1)
        all(iszero,keys(base)) && return Dict{Int,Any}(0=>exp(get(base,0,0)))
    end
    throw(ArgumentError("occupation normalization supports functions and ladder words of one oscillator; unsupported $(x.op)"))
end
function occupation_reconstruct(terms,n,full)
    out=zerooperator(full)
    h=n.atom.data.space
    for k in sort!(collect(keys(terms)))
        f=rebuild_occupation(n,terms[k])
        term=k==0 ? f : generator(h,k>0 ? :adag : :a)^abs(k)*f
        missing=setdiff(full,term.sig.left)
        isempty(missing) || (term=term*identityoperator(missing))
        out+=term
    end
    out
end
function occupation_context(n;max_steps=100000,max_terms=10000,max_depth=256)
    occupation_number(n)
    all(v->v isa Integer && !(v isa Bool) && v>0,(max_steps,max_terms,max_depth)) ||
        throw(ArgumentError("occupation budgets must be positive integers"))
    OccupationContext(n,0,max_steps,max_terms,max_depth)
end
function occupation_normalform(x,n,full;kwargs...)
    ctx=occupation_context(n;kwargs...)
    occupation_reconstruct(occupation_terms(x,ctx),n,full)
end

"""Retain terms with zero occupation change, on the input's ambient space."""
function occupation_diagonal(x::QExpr,n::QExpr;kwargs...)
    normalform_space((x,n),x.sig.left)
    ctx=occupation_context(n;kwargs...)
    terms=occupation_terms(x,ctx)
    occupation_reconstruct(Dict(0=>get(terms,0,0)),n,x.sig.left)
end
