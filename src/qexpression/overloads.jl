const Scalar = Number
scalarzero(c) = isequal(c,0) || isequal(c,0.0)
scalarone(c) = isequal(c,1) || isequal(c,1.0)
function scale(c::Scalar,x::QExpr)
    ismorphism(x) && return morphism_scale(c,x)
    scalarzero(c) && return zerooperator(x.sig)
    scalarone(c) && return x
    x.op===:zero && return x
    x.op===:scale && return scale(c*x.args[1],x.args[2])
    constructor_normalize(raw(:scale,(c,x),x.sig))
end
Base.:*(c::Scalar,x::QExpr)=scale(c,x)
Base.:*(x::QExpr,c::Scalar)=scale(c,x)
exactinv(c::Integer)=one(c)//c
exactinv(c::Complex{<:Integer})=conj(c)*(1//abs2(c))
exactinv(c::Scalar)=inv(c)
Base.:/(x::QExpr,c::Scalar)=scale(exactinv(c),x)
Base.:-(x::QExpr)=scale(-1,x)
Base.:-(a::QExpr,b::QExpr)=a+(-b)
Base.:-(a::QExpr,b::Scalar)=a+(-b)
Base.:-(a::Scalar,b::QExpr)=a+(-b)
function Base.:+(a::QExpr,b::QExpr)
    (ismorphism(a) || ismorphism(b)) && return morphism_add(a,b)
    a.op===:zero && return b
    b.op===:zero && return a
    ca,cb=identitycoef(a),identitycoef(b)
    ca!==nothing && cb!==nothing && return (ca+cb)*IDENTITY
    ca!==nothing && return b+ca
    cb!==nothing && return a+cb
    isequal(a.sig,b.sig) || throw(ArgumentError("sum requires equal signatures"))
    terms=((a.op===:add ? a.args : (a,))..., (b.op===:add ? b.args : (b,))...)
    coeff=Dict{QExpr,Any}(); order=QExpr[]
    for t in terms
        c,base=t.op===:scale ? t.args : (1,t)
        if !haskey(coeff,base); push!(order,base); coeff[base]=c
        else; coeff[base]=simplify_scalar_coefficient(coeff[base]+c); end
    end
    sort!(order;by=structuralkey)
    out=Tuple(scale(coeff[t],t) for t in order if !scalarzero(coeff[t]))
    isempty(out) && return zerooperator(a.sig)
    length(out)==1 && return only(out)
    constructor_normalize(raw(:add,out,a.sig))
end
function Base.:+(a::QExpr,c::Scalar)
    ismorphism(a) && return morphism_scalar_add(a,c)
    scalarzero(c) && return a
    ci=identitycoef(a)
    ci!==nothing && return (ci+c)*IDENTITY
    isendo(a) || throw(ArgumentError("nonzero scalar addition requires an endomorphism"))
    a + c*identityoperator(a.sig.left)
end
Base.:+(c::Scalar,a::QExpr)=a+c
function Base.adjoint(x::QExpr)
    ismorphism(x) && return morphism_adjoint(x)
    x===IDENTITY && return x
    x.op===:adjoint && return only(x.args)
    x.op===:overlap && return overlap(reverse(x.args)...)
    x.op===:trace && return tr(adjoint(only(x.args)))
    x.op===:resolution && return x
    x.op===:bound && return rebuild_bound(x.args[1],x.args[2],adjoint(x.args[3]))
    x.op===:zero && return zerooperator(Signature(x.sig.right,x.sig.left))
    x.op===:identity && return x
    x.op===:scale && return conj(x.args[1])*adjoint(x.args[2])
    x.op===:add && return foldl(+,(adjoint(a) for a in x.args))
    x.op===:mul && return adjoint(x.args[2])*adjoint(x.args[1])
    x.op===:power && return adjoint(x.args[1])^x.args[2]
    x.op===:exp && return exp(adjoint(only(x.args)))
    x.op===:sin && return sin(adjoint(only(x.args)))
    x.op===:cos && return cos(adjoint(only(x.args)))
    x.op===:occupation && return rebuild_occupation(x.args[1],conj(x.args[2]))
    x.op===:partialtrace && return partialtrace(adjoint(x.args[1]),x.args[2])
    if x.atom!==nothing
        x.atom.kind===:generator && return generator_adjoint(x)
        x.atom.kind===:operator && x.atom.data.hermitian && return x
    end
    constructor_normalize(raw(:adjoint,(x,),Signature(x.sig.right,x.sig.left)))
end
Base.transpose(x::QExpr)=throw(ArgumentError("transpose is not defined; use adjoint"))
Base.conj(x::QExpr)=isscalar(x) ? adjoint(x) : throw(ArgumentError("quantum conjugation requires a scalar; use adjoint for a map"))


identitycoef(x::QExpr)=x===IDENTITY ? 1 : x.op===:scale && x.args[2]===IDENTITY ? x.args[1] : nothing
