# The compatibility path explicitly uses ordinary, ungraded symmetric tensors.
# This immutable context is not a registry of models or rewrite rules.
const ORDINARY_TENSOR_CONTEXT=MapContext(:ordinary_quantum;linear=true,dagger=true,monoidal=true,symmetric=true)
ordinary_tensor_context()=ORDINARY_TENSOR_CONTEXT
mapcontext(::Signature)=ordinary_tensor_context()
mapcontext(::AbstractSpace)=ordinary_tensor_context()
function occurrence(m::StateSpaceModel;name=m.name)
    o=MapObject(mapcontext(m),(:occurrence,uuid4(),m.object.key),name,nothing)
    StateSpaceModel(o,name,:occurrence,m.geometry,m.analytic,m.dimension,m.conditions,(parent=m,))
end
function occurrence(h::Union{HilbertSpace,ContinuousSpace};name=h.name)
    r=SpaceRepresentation(occurrence(space_model(h);name);name,algebra=h.algebra)
    h isa ContinuousSpace ? ContinuousSpace(r) : HilbertSpace(r)
end
function composite_models(ms)
    isempty(ms) && throw(ArgumentError("supply models; use tensor_unit_model for the empty tensor"))
    all(m->m isa StateSpaceModel,ms) || throw(ArgumentError("expected state-space models"))
    ctx=mapcontext(first(ms))
    all(m->mapcontext(m)==ctx,ms) || throw(ArgumentError("composite models require one context; legacy support_model provides an explicit ordinary-context adapter"))
    ctx.linear || throw(ArgumentError("linear context required"))
    all(m->m.analytic.completion!==:none,ms) || throw(ArgumentError("state-space composites require Hilbert models"))
    ctx
end
function tensor_model(ms::StateSpaceModel...)
    ctx=composite_models(ms)
    ctx.monoidal || throw(ArgumentError("context has no tensor capability"))
    fs=Tuple(f for m in ms for f in (m.construction===:tensor ? m.data.factors : m.construction===:tensor_unit ? () : (m,)))
    isempty(fs) && return tensor_unit_model(ctx)
    length(fs)==1 && return only(fs)
    o=foldl(tensor,(m.object for m in fs))
    ds=map(state_dimension,fs)
    dim=all(d->d isa Integer,ds) ? prod(ds) : nothing
    cs=Tuple(unique(c for m in fs for c in geometry_conditions(m)))
    complete=all(m->m.analytic.completion===:finite_complete,fs)
    StateSpaceModel(o,o.name,:tensor,nothing,AnalyticStructure(:tensor,:declared,nothing,
        complete ? :finite_complete : :declared,:factorwise),dim,cs,(factors=fs,))
end
function direct_sum_model(ms::StateSpaceModel...)
    ctx=composite_models(ms)
    fs=Tuple(ms)
    o=MapObject(ctx,(:direct_sum,Tuple(m.object.key for m in fs)),Symbol(join(string.(getproperty.(fs,:name)),"⊕")),nothing)
    ds=map(state_dimension,fs)
    dim=all(d->d isa Integer,ds) ? sum(ds) : nothing
    cs=Tuple(unique(c for m in fs for c in geometry_conditions(m)))
    complete=all(m->m.analytic.completion===:finite_complete,fs)
    StateSpaceModel(o,o.name,:direct_sum,nothing,AnalyticStructure(:direct_sum,:declared,nothing,
        complete ? :finite_complete : :declared,:summandwise),dim,cs,(summands=fs,))
end
function sector_model(m::StateSpaceModel,label)
    value=geometry_value(label)
    o=MapObject(mapcontext(m),(:formal_sector,m.object.key,value),Symbol(m.name,"_sector"),nothing)
    StateSpaceModel(o,o.name,:formal_sector,nothing,
        AnalyticStructure(:unspecified,:declared,nothing,:declared,:unspecified),nothing,
        (m.conditions...,GeometryCondition(:sector_projector_unspecified,(value,))),(parent=m,label=value))
end
