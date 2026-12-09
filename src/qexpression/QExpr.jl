struct QAtomic
    kind::Symbol
    key::Any
    name::Symbol
    data::Any
end
Base.isequal(a::QAtomic,b::QAtomic) = a.kind === b.kind && isequal(a.key,b.key) && isequal(a.data,b.data)
Base.:(==)(a::QAtomic,b::QAtomic) = isequal(a,b)
Base.hash(a::QAtomic,h::UInt) = hash((a.kind,a.key,a.data),h)
struct QExpr
    op::Symbol
    args::Tuple
    atom::Union{Nothing,QAtomic}
    sig::Signature
    function QExpr(op,args,atom,sig,::Val{:validated})
        new(op,Tuple(args),atom,sig)
    end
end
raw(op,args,sig; atom=nothing) = QExpr(op,args,atom,sig,Val(:validated))
signature(x::QExpr) = x.sig
isket(x::QExpr) = !isempty(x.sig.left) && isempty(x.sig.right)
isbra(x::QExpr) = isempty(x.sig.left) && !isempty(x.sig.right)
isoperator(x::QExpr) = !isempty(x.sig.left) && !isempty(x.sig.right)
isscalar(x::QExpr) = isempty(x.sig.left) && isempty(x.sig.right)
isendo(x::QExpr) = isequal(x.sig.left,x.sig.right)
Base.isequal(a::QExpr,b::QExpr) = a.op === b.op && isequal(a.args,b.args) && isequal(a.atom,b.atom) && isequal(a.sig,b.sig)
Base.:(==)(a::QExpr,b::QExpr) = isequal(a,b)
Base.hash(a::QExpr,h::UInt) = hash((a.op,a.args,a.atom,a.sig),h)
