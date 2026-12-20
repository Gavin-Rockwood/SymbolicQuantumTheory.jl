qtrace(a) = throw(ArgumentError("formal trace cannot be numerically evaluated"))
function rebuild_custom_scalar(::typeof(qtrace),args)
    x=only(args)
    x isa QExpr || throw(ArgumentError("trace operand must remain an endomorphism"))
    term=tr(x)
    scalarcall(qtrace,term.args...)
end
function tr(x::QExpr;model=nothing)
    model!==nothing && return model_scalar(finite_trace(x,model),model)
    ismorphism(x) && throw(ArgumentError("context has no declared trace; supply a representation"))
    isendo(x) || throw(ArgumentError("trace requires an endomorphism"))
    raw(:trace,(x,),Signature())
end

function reduce_trace(x,work)
    islegacy_scalar(x) && return x
    x.op===:zero && return quantum_scalar(0)
    x.op===:scale && return x.args[1]*tr(x.args[2])
    x.op===:add && return overlap_sum(x.args,tr,work)
    if x.op===:identity
        ds=map(dimension,x.sig.left)
        all(d->d!==nothing,ds) && return quantum_scalar(prod(ds;init=1))
    end
    x.atom!==nothing && x.atom.kind===:operator && x.atom.data.unittrace && return quantum_scalar(1)
    if x.op===:mul
        a,b=x.args
        islegacy_scalar(a) && return a*tr(b)
        isket(a) && isbra(b) && return overlap(adjoint(b),a)
    end
    nothing
end

function partialtrace(x::QExpr,factors;model=nothing)
    if model!==nothing
        result=finite_partialtrace(x,model,factors)
        return result isa Number ? model_scalar(result,model) : result
    end
    ismorphism(x) && throw(ArgumentError("abstract partial trace requires explicit duality and trace data"))
    isendo(x) || throw(ArgumentError("partial trace requires an endomorphism"))
    fs=boundary(factors)
    all(h->h in x.sig.left,fs) || throw(ArgumentError("trace factors must be explicit tensor boundary factors, not modes"))
    isempty(fs) && return x
    x.op===:zero && return zerooperator(Signature(setdiff(x.sig.left,fs),setdiff(x.sig.right,fs)))
    isequal(fs,x.sig.left) && return tr(x)
    x.op===:scale && return x.args[1]*partialtrace(x.args[2],fs)
    x.op===:add && return foldl(+,(partialtrace(t,fs) for t in x.args))
    if x.op===:identity
        ds=map(dimension,fs)
        all(d->d!==nothing,ds) && return prod(ds)*identityoperator(setdiff(x.sig.left,fs))
    end
    if x.op===:mul
        a,b=x.args
        islegacy_scalar(a) && return a*partialtrace(b,fs)
        if isoperator(a) && isoperator(b) && isempty(intersect(scope(a),scope(b)))
            all(h->h in a.sig.left,fs) && return partialtrace(a,fs)*b
            all(h->h in b.sig.left,fs) && return a*partialtrace(b,fs)
        end
        if isket(a) && isbra(b) && a.op===:mul && adjoint(b).op===:mul && all(isket,a.args) && all(isket,adjoint(b).args)
            al,ar=a.args; bl,br=adjoint(b).args
            if isequal(fs,al.sig.left) && isequal(al.sig,bl.sig)
                return overlap(bl,al)*(ar*adjoint(br))
            elseif isequal(fs,ar.sig.left) && isequal(ar.sig,br.sig)
                return overlap(br,ar)*(al*adjoint(bl))
            end
        end
    end
    # The scalar bridge cannot represent non-scalar partial traces; preserve validated node.
    raw(:partialtrace,(x,fs),Signature(setdiff(x.sig.left,fs),setdiff(x.sig.right,fs)))
end
