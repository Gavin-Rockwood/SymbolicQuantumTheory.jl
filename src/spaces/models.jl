# The compatibility path explicitly uses ordinary, ungraded symmetric tensors.
# This immutable context is not a registry of models or rewrite rules.
const ORDINARY_TENSOR_CONTEXT=MapContext(:ordinary_quantum;linear=true,dagger=true,monoidal=true,symmetric=true)
ordinary_tensor_context()=ORDINARY_TENSOR_CONTEXT
mapcontext(::Signature)=ordinary_tensor_context()
mapcontext(::AbstractSpace)=ordinary_tensor_context()
function finite_hilbert_model(name::Symbol,n::Integer;context=MapContext(name;linear=true,dagger=true,monoidal=true,symmetric=true))
    n>0 && !(n isa Bool) || throw(ArgumentError("finite model dimension must be positive"))
    context.linear && context.dagger || throw(ArgumentError("finite Hilbert models require linear and dagger capabilities"))
    StateSpaceModel(MapObject(context,name),name,:finite_hilbert,nothing,
        AnalyticStructure(:finite,:standard,nothing,:finite_complete,:all),Int(n),(),(orthonormal=true,))
end
function occurrence(m::StateSpaceModel;name=m.name)
    o=MapObject(mapcontext(m),(:occurrence,uuid4(),m.object.key),name,nothing)
    StateSpaceModel(o,name,:occurrence,m.geometry,m.analytic,m.dimension,m.conditions,(parent=m,))
end
function occurrence(h::Union{HilbertSpace,ContinuousSpace};name=h.name)
    r=SpaceRepresentation(occurrence(space_model(h);name);name,algebra=h.algebra)
    h isa ContinuousSpace ? ContinuousSpace(r) : HilbertSpace(r)
end
function tensor_unit_model(ctx::MapContext)
    ctx.linear && ctx.dagger || throw(ArgumentError("Hilbert tensor unit requires linear and dagger capabilities"))
    StateSpaceModel(tensorunit(ctx),:𝟙,:tensor_unit,nothing,
        AnalyticStructure(:finite,:standard,nothing,:finite_complete,:all),1,(),(orthonormal=true,))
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
# A support occurrence in the compatibility context is intentionally distinct
# from the abstract model. There is no implicit cross-context morphism.
function support_model(h::Union{HilbertSpace,ContinuousSpace})
    m=space_model(h)
    o=MapObject(ordinary_tensor_context(),(:support,spacekey(h),m.object.key),h.name,nothing)
    StateSpaceModel(o,h.name,:support,m.geometry,m.analytic,m.dimension,
        (m.conditions...,GeometryCondition(:ordinary_tensor_adapter,())),(parent=m,))
end
support_model(h::TensorSpace)=isempty(h.factors) ? tensor_unit_model(ordinary_tensor_context()) : tensor_model(map(support_model,h.factors)...)
space_model(h::TensorSpace)=support_model(h)
space_model(h::SectorSpace)=sector_model(support_model(h.parent),h.label)
support_model(h::SectorSpace)=space_model(h)
function support_model(h::AbstractSpace)
    o=MapObject(ordinary_tensor_context(),(:support,spacekey(h)),Symbol(nameof(typeof(h))),nothing)
    StateSpaceModel(o,o.name,:legacy_support,nothing,
        AnalyticStructure(:unspecified,:declared,nothing,:declared,:unspecified),state_dimension(h),
        (GeometryCondition(:ordinary_tensor_adapter,()),GeometryCondition(:legacy_hilbert_assumption,())),(legacy_space=h,))
end
geometry_conditions(h::TensorSpace)=geometry_conditions(space_model(h))
geometry_conditions(h::SectorSpace)=geometry_conditions(space_model(h))

function bundle_tensor_check(a,b)
    a.context==b.context || throw(ArgumentError("bundle products require a shared context"))
    a.context.monoidal || throw(ArgumentError("bundle products require tensor capability"))
    a.triviality===:trivial && b.triviality===:trivial || throw(ArgumentError("bundle products currently require explicit trivializations"))
    a.fiber_model.scalar===b.fiber_model.scalar || throw(ArgumentError("fiber scalar fields differ"))
    a.dimension!==nothing && b.dimension!==nothing || throw(ArgumentError("known fiber ranks required"))
end
function derived_bundle(a,b,base,kind)
    pairing=a.fiber_model.pairing===:standard && b.fiber_model.pairing===:standard ? :standard : :none
    fm=FiberModel(a.dimension*b.dimension;scalar=a.fiber_model.scalar,pairing)
    id=uuid5(a.id,string(kind,b.id))
    cs=(a.conditions...,b.conditions...,GeometryCondition(kind,(a.id,b.id)))
    Bundle(id,Symbol(a.name,"⊗",b.name),base,fm,:unspecified,:trivial,a.context,Algebra(),cs)
end
function fiberwise_tensor(a::Bundle,b::Bundle)
    bundle_tensor_check(a,b)
    a.base==b.base || throw(ArgumentError("fiberwise tensor requires the exact same base"))
    derived_bundle(a,b,a.base,:fiberwise_tensor)
end
function external_tensor(a::Bundle,b::Bundle)
    bundle_tensor_check(a,b)
    points=Tuple((x,y) for x in base_points(a.base) for y in base_points(b.base))
    base=DiscreteBase(uuid5(a.base.id,string(:external,b.base.id)),Symbol(a.base.name,"×",b.base.name),points)
    derived_bundle(a,b,base,:external_tensor)
end
