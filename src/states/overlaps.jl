qoverlap(a,b) = throw(ArgumentError("formal overlap cannot be numerically evaluated"))

function overlap_tensor_pairs(a,b)
    a.op===:mul && b.op===:mul && all(isket,a.args) && all(isket,b.args) || return nothing
    al,ar=a.args; bl,br=b.args
    isequal(al.sig,bl.sig) && isequal(ar.sig,br.sig) && return ((al,bl),(ar,br))
    isequal(al.sig,br.sig) && isequal(ar.sig,bl.sig) && return ((al,br),(ar,bl))
    nothing
end

function overlap(a::QExpr,b::QExpr;model=nothing)
    model!==nothing && return model_scalar(finite_overlap(a,b,model),model)
    isket(a) && isket(b) || throw(ArgumentError("overlap requires kets"))
    isequal(a.sig,b.sig) || throw(ArgumentError("overlap requires equal ket signatures"))
    raw(:overlap,(a,b),Signature())
end

function reduce_overlap(a,b,work)
    a.op===:add && return overlap_sum(a.args,t->overlap(t,b),work)
    b.op===:add && return overlap_sum(b.args,t->overlap(a,t),work)
    a.op===:scale && return conj(a.args[1])*overlap(a.args[2],b)
    b.op===:scale && return b.args[1]*overlap(a,b.args[2])
    a.op===:zero || b.op===:zero ? (return quantum_scalar(0)) : nothing
    if a.atom!==nothing && b.atom!==nothing && a.atom.kind===:eigenket && b.atom.kind===:eigenket
        for f in (a.atom.data.family,b.atom.data.family)
            value=f.overlap_hook(a,b)
            value===nothing || return quantum_scalar(value)
        end
    end
    isequal(a,b) && normalization(a)===true && return quantum_scalar(1)
    if a.atom!==nothing && b.atom!==nothing && a.atom.kind===:eigenket && b.atom.kind===:eigenket && isequal(a.atom.data.family,b.atom.data.family) && a.atom.data.family.orthogonal
        la,lb=a.atom.data.labels,b.atom.data.labels
        if all(v -> v isa Number && !(v isa Symbolics.Num), (la...,lb...))
            !isequal(la,lb) && return quantum_scalar(0)
        end
        da,db=a.atom.data.degeneracy,b.atom.data.degeneracy
        da!==nothing && db!==nothing && da isa Integer && db isa Integer && da!=db && return quantum_scalar(0)
    end
    pairs=overlap_tensor_pairs(a,b)
    pairs===nothing || return overlap(pairs[1]...)*overlap(pairs[2]...)
    nothing
end

function overlap_sum(terms,make,work)
    foldl(+,map(terms) do t
        simplify_tick!(work)
        make(t)
    end)
end

is_overlap_call(x) = x isa SymbolicUtils.BasicSymbolic && TI.iscall(x) && TI.operation(x)===qoverlap

# Native Complex{Num} conjugation negates the imaginary component. Recognize that
# exact representation of a conjugated overlap and apply <a|b>* = <b|a> only
# during explicit simplification. Never sort the original arguments.
function conjugated_overlap(x)
    x isa Complex{<:Symbolics.Num} || return nothing
    re = SymbolicUtils.unwrap(real(x))
    re isa SymbolicUtils.BasicSymbolic && TI.iscall(re) && TI.operation(re) === real || return nothing
    call = only(TI.arguments(re))
    call isa SymbolicUtils.BasicSymbolic && TI.iscall(call) && TI.operation(call) === qoverlap || return nothing
    isequal(SymbolicUtils.unwrap(imag(x)), -imag(call)) || return nothing
    a,b = map(SymbolicUtils.unwrap_const,TI.arguments(call))
    scalarcall(qoverlap,b,a)
end
