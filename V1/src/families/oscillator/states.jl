function oscillator_valid(kind,labels)
    length(labels)==1 || throw(ArgumentError("oscillator states require one label"))
    v=only(labels)
    if v isa Symbolics.Num
        unwrapped=SymbolicUtils.unwrap(v)
        unwrapped isa Number || return true
        v=unwrapped
    end
    v isa Complex && (real(v) isa Symbolics.Num || imag(v) isa Symbolics.Num) && kind===:coherent && return true
    valid = kind===:number ? v isa Real && isfinite(v) && v>=0 && isinteger(v) :
            v isa Number && isfinite(v)
    valid || throw(ArgumentError("label violates $kind domain"))
    true
end
function oscillator_family(h,name)
    name in (:number,:coherent) || throw(ArgumentError("no oscillator family $name"))
    o=operators(h)
    number=name===:number
    EigenFamily((spacekey(h),name),h,name,(number ? o.n : o.a,),(identity,),
        ls->oscillator_valid(name,ls),true,name,number,UnitNorm(),
        oscillator_overlap,number ? StateNotation() : StateNotation(qualifier=:coh),
        number ? oscillator_action : no_state_rule,number ? no_state_rule : oscillator_expectation)
end
function oscillator_overlap(a,b)
    da,db=a.atom.data,b.atom.data; fa,fb=da.family,db.family
    isequal(fa.space,fb.space) || return nothing
    fa.kind in (:number,:coherent) && fb.kind in (:number,:coherent) || return nothing
    fa.kind in (:number,:coherent) && !da.normalized && return nothing
    fb.kind in (:number,:coherent) && !db.normalized && return nothing
    u,v=only(da.labels),only(db.labels)
    if isequal(fa,fb)
        fa.kind===:number && return delta(u,v)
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
        return conj(oscillator_overlap(b,a))
    end
    nothing
end
function oscillator_action(a,b)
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
