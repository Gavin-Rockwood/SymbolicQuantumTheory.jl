function productsig(a::QExpr,b::QExpr)
    la,ra,lb,rb=a.sig.left,a.sig.right,b.sig.left,b.sig.right
    c=intersect(ra,lb)
    isoperator(a) && isket(b) && length(c)!=length(ra) && throw(ArgumentError("operator inputs must all be supplied by ket"))
    isbra(a) && isoperator(b) && length(c)!=length(lb) && throw(ArgumentError("operator outputs must all be supplied to bra"))
    Signature((la...,setdiff(lb,c)...),(rb...,setdiff(ra,c)...))
end
function product(a::QExpr,b::QExpr)
    (ismorphism(a) || ismorphism(b)) && return compose(a,b)
    a === IDENTITY && return b
    b === IDENTITY && return a
    sig=productsig(a,b)
    (a.op===:zero || b.op===:zero) && return zerooperator(sig)
    a.op===:identity && isequal(sig,b.sig) && return b
    b.op===:identity && isequal(sig,a.sig) && return a
    raw(:mul,(a,b),sig)
end
Base.:*(a::QExpr,b::QExpr) = constructor_normalize(product(a,b))
Base.:*(a::QExpr,b::QExpr,c::QExpr,rest::QExpr...) = foldl(*,(a,b,c,rest...))
