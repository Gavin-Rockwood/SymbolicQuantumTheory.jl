fock_state(h,n;kw...)=ket(eigenfamily(h,:number),n;kw...)
position_state(h,q;kw...)=ket(eigenfamily(h,:position),q;kw...)
momentum_state(h,k;kw...)=ket(eigenfamily(h,:momentum),k;kw...)
coherent_state(h,a;kw...)=ket(eigenfamily(h,:coherent),a;kw...)
function canonical_valid(kind,labels)
    length(labels)==1 || throw(ArgumentError("canonical states require one label"))
    v=only(labels)
    if v isa Symbolics.Num
        unwrapped=SymbolicUtils.unwrap(v)
        unwrapped isa Number || return true
        v=unwrapped
    end
    v isa Complex && (real(v) isa Symbolics.Num || imag(v) isa Symbolics.Num) && kind===:coherent && return true
    valid = kind===:number ? v isa Real && isfinite(v) && v>=0 && isinteger(v) :
            kind===:coherent ? v isa Number && isfinite(v) : v isa Real && isfinite(v)
    valid || throw(ArgumentError("label violates $kind domain"))
    true
end
function canonical_family(h,name)
    name in (:number,:position,:momentum,:coherent) || throw(ArgumentError("no default family $name on this algebra"))
    o=operators(h); obs=name===:number ? o.n : name===:position ? o.x : name===:momentum ? o.p : o.a
    convention=name in (:position,:momentum) ? DeltaNormalized(ContinuousMeasure(name===:position ? :dx : :dp)) : UnitNorm()
    notation = name === :number ? StateNotation() :
        name === :coherent ? StateNotation(qualifier=:coh) :
        StateNotation(qualifier=name === :position ? :x : :p, roman=false)
    EigenFamily((spacekey(h),name),h,name,(obs,),(identity,),ls->canonical_valid(name,ls),convention isa UnitNorm,name,name!==:coherent,convention,canonical_overlap,notation)
end
qfactorial(v)=factorial(BigInt(v))
function canonical_overlap(a,b)
    da,db=a.atom.data,b.atom.data; fa,fb=da.family,db.family
    isequal(fa.space,fb.space) || return nothing
    fa.kind in (:number,:position,:momentum,:coherent) && fb.kind in (:number,:position,:momentum,:coherent) || return nothing
    fa.kind in (:number,:coherent) && !da.normalized && return nothing
    fb.kind in (:number,:coherent) && !db.normalized && return nothing
    u,v=only(da.labels),only(db.labels)
    if isequal(fa,fb)
        fa.kind===:number && return delta(u,v)
        fa.kind in (:position,:momentum) && return delta(u,v,fa.convention.measure)
        if fa.kind===:coherent
            isequal(u,v) && da.normalized && db.normalized && return 1
            if structuralkey(a)<structuralkey(b)
                return conj(exp(-conj(v)*v/2-conj(u)*u/2+conj(v)*u))
            end
            return exp(-conj(u)*u/2-conj(v)*v/2+conj(u)*v)
        end
    elseif fa.kind===:number && fb.kind===:coherent
        fac=u isa Symbolics.Num ? scalarcall(qfactorial,u;real=true) : factorial(BigInt(u))
        return exp(-conj(v)*v/2)*v^u/exactroot(fac)
    elseif fa.kind===:coherent && fb.kind===:number
        return conj(canonical_overlap(b,a))
    end
    nothing
end
function canonical_action(a,b)
    f=b.atom.data.family
    f.kind===:number && normalization(b)===true && isgen(a) && isequal(a.atom.data.space,f.space) || return nothing
    a.atom.data.label===nothing || return nothing
    v=only(b.atom.data.labels); name=a.atom.name
    name in (:a,:adag) || return nothing
    if name===:a
        v isa Symbolics.Num && return nothing
        iszero(v) && return zerooperator(b.sig)
        return exactroot(v)*ket(f,v-1)
    end
    exactroot(v+1)*ket(f,v+1)
end
