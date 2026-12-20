# Fixed construction identities are part of the calculus contract. A parameter
# may occur in coefficients, but not in the object being differentiated.
series_depends(x::MapObject,ctx::SeriesContext)=series_depends(x.key,ctx)
series_depends(x::GeometryCondition,ctx::SeriesContext)=series_depends(x.data,ctx)
series_depends(x::DiscreteBase,ctx::SeriesContext)=series_depends(x.sites,ctx)
series_depends(x::Bundle,ctx::SeriesContext)=series_depends(x.base,ctx) || series_depends(x.conditions,ctx)
series_depends(x::StateSpaceModel,ctx::SeriesContext)=series_depends(x.object,ctx) || series_depends(x.dimension,ctx) || series_depends(x.geometry,ctx) || series_depends(x.conditions,ctx) || series_depends(x.data,ctx)
function series_depends(x::AbstractSpace,ctx::SeriesContext)
    series_depends(spacekey(x),ctx) && return true
    x isa Union{HilbertSpace,ContinuousSpace} && return series_depends(space_model(x),ctx)
    x isa FockSpace && return series_depends(x.oneparticle,ctx)
    x isa SectorSpace && return series_depends(x.parent,ctx)
    x isa TensorSpace && return any(f->series_depends(f,ctx),x.factors)
    x isa Union{FiberSpace,SectionSpace} && return series_depends(x.bundle,ctx)
    false
end
function check_fixed_typing(x::QExpr,ctx)
    endpoints=ismorphism(x) ? (domain(x),codomain(x)) : (x.sig.left...,x.sig.right...)
    any(e->series_depends(e,ctx),endpoints) && throw(ArgumentError("parameter-dependent fibers/typing require explicit fixed-fiber identification or transport before calculus"))
    if x.atom!==nothing && hasproperty(x.atom.data,:finite_source)
        any(m->series_depends(m,ctx),(x.atom.data.finite_source,x.atom.data.finite_target)) &&
            throw(ArgumentError("parameter-dependent model construction requires explicit transport"))
    end
    for a in x.args;a isa QExpr && check_fixed_typing(a,ctx);end
    nothing
end
