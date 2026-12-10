qtrace(a) = throw(ArgumentError("formal trace cannot be numerically evaluated"))
function tr(x::QExpr;model=nothing)
    model!==nothing && return finite_trace(x,model)
    ismorphism(x) && throw(ArgumentError("context has no declared trace; supply a representation"))
    isendo(x) || throw(ArgumentError("trace requires an endomorphism"))
    x.op===:zero && return 0
    x.op===:scale && return x.args[1]*tr(x.args[2])
    x.op===:add && return sum(tr(t) for t in x.args)
    if x.op===:identity
        ds=map(dimension,x.sig.left)
        all(d->d!==nothing,ds) && return prod(ds;init=1)
    end
    x.atom!==nothing && x.atom.kind===:operator && x.atom.data.unittrace && return 1
    if x.op===:mul
        a,b=x.args
        isket(a) && isbra(b) && return overlap(adjoint(b),a)
    end
    scalarcall(qtrace,x)
end

function partialtrace(x::QExpr,factors;model=nothing)
    model!==nothing && return finite_partialtrace(x,model,factors)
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
