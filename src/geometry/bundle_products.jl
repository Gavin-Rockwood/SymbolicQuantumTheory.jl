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
