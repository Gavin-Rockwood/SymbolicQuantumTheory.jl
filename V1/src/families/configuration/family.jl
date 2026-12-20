function configuration_valid(labels)
    length(labels)==1 || throw(ArgumentError("configuration-line states require one label"))
    v=only(labels)
    if v isa Symbolics.Num
        u=SymbolicUtils.unwrap(v)
        u isa Number || return true
        v=u
    end
    v isa Real && isfinite(v) || throw(ArgumentError("configuration label must be finite and real"))
    true
end

function configuration_family(h,name)
    name in (:position,:momentum) || throw(ArgumentError("no configuration-line family $name"))
    position=name===:position
    o=operators(h)
    convention=DeltaNormalized(ContinuousMeasure(position ? :dx : :dp))
    notation=StateNotation(qualifier=position ? :x : :p,roman=false)
    EigenFamily((spacekey(h),name),h,name,(position ? o.x : o.p,),(identity,),
        configuration_valid,false,name,true,convention,configuration_overlap,notation)
end
function configuration_overlap(a,b)
    da,db=a.atom.data,b.atom.data
    isequal(da.family,db.family) || return nothing
    delta(only(da.labels),only(db.labels),da.family.convention.measure)
end

"""Formal one-dimensional Cartesian position and momentum with explicit CCR scale."""
function configuration_algebra(;hbar)
    quantum_positive(hbar,"hbar")
    product=(a,b)->configuration_product(a,b,hbar)
    Algebra(;generators=(:x,:p),adjoints=(x=:x,p=:p),product_rule=product,
        family_factory=configuration_family,
        families=(position=h -> configuration_family(h, :position),
                  momentum=h -> configuration_family(h, :momentum),))
end
function configuration_product(a,b,hbar)
    isgen(a) && isgen(b) && a.atom.data.space==b.atom.data.space || return nothing
    a.atom.data.label===nothing && b.atom.data.label===nothing || return nothing
    a.atom.name===:p && b.atom.name===:x || return nothing
    b*a-im*hbar*identityoperator(a.atom.data.space)
end

function quantum_positive(x,name)
    x isa Real && !(x isa Bool) && !(x isa Symbolics.Num) && isfinite(x) && x>0 ||
        throw(ArgumentError("$name must be a concrete positive finite real value in the declared units"))
end
