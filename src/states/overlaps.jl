qoverlap(a,b) = throw(ArgumentError("formal overlap cannot be numerically evaluated"))
function overlap(a::QExpr,b::QExpr;model=nothing)
    model!==nothing && return finite_overlap(a,b,model)
    isket(a) && isket(b) || throw(ArgumentError("overlap requires kets"))
    isequal(a.sig,b.sig) || throw(ArgumentError("overlap requires equal ket signatures"))
    a.op===:scale && return conj(a.args[1])*overlap(a.args[2],b)
    b.op===:scale && return b.args[1]*overlap(a,b.args[2])
    a.op===:zero || b.op===:zero ? (return 0) : nothing
    if a.atom!==nothing && b.atom!==nothing && a.atom.kind===:eigenket && b.atom.kind===:eigenket
        for f in (a.atom.data.family,b.atom.data.family)
            value=f.overlap_hook(a,b)
            value===nothing || return value
        end
    end
    isequal(a,b) && normalization(a)===true && return 1
    if a.atom!==nothing && b.atom!==nothing && a.atom.kind===:eigenket && b.atom.kind===:eigenket && isequal(a.atom.data.family,b.atom.data.family) && a.atom.data.family.orthogonal
        la,lb=a.atom.data.labels,b.atom.data.labels
        if all(v -> v isa Number && !(v isa Symbolics.Num), (la...,lb...))
            !isequal(la,lb) && return 0
        end
        da,db=a.atom.data.degeneracy,b.atom.data.degeneracy
        da!==nothing && db!==nothing && da isa Integer && db isa Integer && da!=db && return 0
    end
    if a.op===:mul && b.op===:mul && all(isket,a.args) && all(isket,b.args)
        al,ar=a.args; bl,br=b.args
        if isequal(al.sig,bl.sig) && isequal(ar.sig,br.sig)
            return overlap(al,bl)*overlap(ar,br)
        elseif isequal(al.sig,br.sig) && isequal(ar.sig,bl.sig)
            return overlap(al,br)*overlap(ar,bl)
        end
    end
    # The complex scalar term keeps the requested bra/ket order. Conjugation is
    # an algebraic operation, not a choice of storage order for the two states.
    scalarcall(qoverlap,a,b)
end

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
    overlap(b,a)
end
