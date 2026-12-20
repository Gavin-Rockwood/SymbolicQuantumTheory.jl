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
    sig::Union{Signature,MorphismSignature}
    function QExpr(op,args,atom,sig,::Val{:validated})
        sig isa Signature && validate_legacy_exchange(sig)
        new(op,Tuple(args),atom,sig)
    end
end
raw(op,args,sig; atom=nothing) = QExpr(op,args,atom,sig,Val(:validated))
signature(x::QExpr) = x.sig
isket(x::QExpr;model=nothing) = model===nothing ? (x.sig isa Signature && !isempty(x.sig.left) && isempty(x.sig.right)) : finite_kind(x,model,:isket)
isbra(x::QExpr;model=nothing) = model===nothing ? (x.sig isa Signature && isempty(x.sig.left) && !isempty(x.sig.right)) : finite_kind(x,model,:isbra)
isoperator(x::QExpr;model=nothing) = model===nothing ? (x.sig isa Signature && !isempty(x.sig.left) && !isempty(x.sig.right)) : finite_kind(x,model,:isoperator)
islegacy_scalar(x::QExpr) = x.sig isa Signature && isempty(x.sig.left) && isempty(x.sig.right)
function isscalar(x::QExpr;model=nothing)
    model!==nothing && return finite_kind(x,model,:isscalar)
    islegacy_scalar(x) && return true
    x.sig isa MorphismSignature || return false
    ctx=x.sig.domain.context
    ctx.monoidal && x.sig.domain==x.sig.codomain==tensorunit(ctx)
end
isendo(x::QExpr) = x.sig isa MorphismSignature ? x.sig.domain==x.sig.codomain : isequal(x.sig.left,x.sig.right)
Base.isequal(a::QExpr,b::QExpr) = a.op === b.op && isequal(a.args,b.args) && isequal(a.atom,b.atom) && isequal(a.sig,b.sig)
Base.:(==)(a::QExpr,b::QExpr) = isequal(a,b)
Base.hash(a::QExpr,h::UInt) = hash((a.op,a.args,a.atom,a.sig),h)
