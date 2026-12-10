function invertible(x::QExpr)
    x.op===:identity && return true
    x.atom!==nothing && x.atom.kind===:operator && return x.atom.data.invertible
    isgen(x) && x.atom.name in algebra(x.atom.data.space).invertible_generators
end
function Base.:^(x::QExpr,n::Integer)
    ismorphism(x) && return morphism_power(x,n)
    isendo(x) || throw(ArgumentError("powers require an endomorphism"))
    n==0 && return identityoperator(x.sig.left)
    n==1 && return x
    x.op===:occupation && return rebuild_occupation(x.args[1],x.args[2]^n)
    n<0 && !invertible(x) && throw(ArgumentError("negative power requires declared invertibility"))
    x.op===:identity && return x
    x.op===:zero && n>0 && return x
    constructor_normalize(raw(:power,(x,n),x.sig))
end
function Base.exp(x::QExpr)
    ismorphism(x) && require_linear(x)
    isendo(x) || throw(ArgumentError("exponential requires an endomorphism"))
    x.op===:zero && return expression_identity(x)
    constructor_normalize(raw(:exp,(x,),x.sig))
end
Base.literal_pow(::typeof(^),x::QExpr,::Val{n}) where {n}=x^n
Base.inv(x::QExpr)=x^(-1)
