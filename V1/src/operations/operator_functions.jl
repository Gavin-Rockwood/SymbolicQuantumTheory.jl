function invertible(x::QExpr)
    x.op in (:identity,:exp) && return true
    x.atom!==nothing && x.atom.kind===:operator && return x.atom.data.invertible
    isgen(x) && x.atom.name in algebra(x.atom.data.space).invertible_generators
end
function Base.:^(x::QExpr,n::Integer)
    # This uses only powers of the *same* formal exponential. It does not
    # combine exponentials with distinct exponents.
    n<0 && x.op===:exp && return exp(n*only(x.args))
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
function exponential_inverse_product(a::QExpr,b::QExpr)
    a.op===:exp && b.op===:exp && a.sig==b.sig || return nothing
    x,y=only(a.args),only(b.args)
    # A previous local simplification pass can distribute a negated sum.
    opposite=isequal(x,-y) || isequal(y,-x) ||
        (x.op===:add && y.op===:add && (x+y).op===:zero)
    opposite ? expression_identity(a) : nothing
end
function Base.exp(x::QExpr)
    ismorphism(x) && require_linear(x)
    isendo(x) || throw(ArgumentError("exponential requires an endomorphism"))
    x.op===:zero && return expression_identity(x)
    constructor_normalize(raw(:exp,(x,),x.sig))
end
function operator_trig(op, x::QExpr)
    ismorphism(x) && require_linear(x)
    isendo(x) || throw(ArgumentError("$op requires an endomorphism"))
    x.op===:zero && return op===:cos ? expression_identity(x) : x
    constructor_normalize(raw(op,(x,),x.sig))
end
Base.sin(x::QExpr)=operator_trig(:sin,x)
Base.cos(x::QExpr)=operator_trig(:cos,x)
operator_trig_function(op)=op===:sin ? sin : cos
Base.literal_pow(::typeof(^),x::QExpr,::Val{n}) where {n}=x^n
Base.inv(x::QExpr)=x^(-1)
