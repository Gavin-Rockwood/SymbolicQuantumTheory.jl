"""Analytic data are declarations unless `completion == :finite_complete`."""
struct AnalyticStructure
    regularity::Symbol
    pairing::Symbol
    measure::Union{Nothing,BaseMeasure}
    completion::Symbol
    operator_domain::Symbol
end
struct StateSpaceModel
    object::MapObject
    name::Symbol
    construction::Symbol
    geometry::Union{Nothing,Bundle}
    analytic::AnalyticStructure
    dimension::Any
    conditions::Tuple
    data::NamedTuple
end
StateSpaceModel(o,n,c,g,a,d,cs)=StateSpaceModel(o,n,c,g,a,d,cs,(;))
Base.isequal(a::StateSpaceModel,b::StateSpaceModel)=a.object==b.object
Base.:(==)(a::StateSpaceModel,b::StateSpaceModel)=isequal(a,b)
Base.hash(a::StateSpaceModel,h::UInt)=hash(a.object,h)
mapcontext(m::StateSpaceModel)=m.object.context
geometry_conditions(m::StateSpaceModel)=m.conditions
state_dimension(m::StateSpaceModel)=m.dimension
geometric_origin(m::StateSpaceModel)=m.geometry
function abstract_hilbert_model(name::Symbol;dimension=nothing)
    dimension isa Integer && (dimension isa Bool || dimension<=0) && throw(ArgumentError("dimension must be positive"))
    ctx=MapContext(name;linear=true,dagger=true,monoidal=true)
    StateSpaceModel(MapObject(ctx,name),name,:abstract_hilbert,nothing,
        AnalyticStructure(:unspecified,:declared,nothing,:declared,:unspecified),dimension,
        (GeometryCondition(:abstract_hilbert_declared,()),))
end
"""An explicit algebra realization on a state-space model; identity is occurrence-specific."""
struct SpaceRepresentation
    id::UUID
    name::Symbol
    model::StateSpaceModel
    algebra::Algebra
end
function SpaceRepresentation(model::StateSpaceModel;name=model.name,algebra=Algebra())
    model.analytic.completion!==:none || throw(ArgumentError("quantum space adapters require a Hilbert model"))
    SpaceRepresentation(uuid4(),name,model,algebra)
end
space_model(r::SpaceRepresentation)=r.model
space_representation(r::SpaceRepresentation)=r
geometric_origin(r::SpaceRepresentation)=geometric_origin(r.model)
state_dimension(r::SpaceRepresentation)=state_dimension(r.model)
geometry_conditions(r::SpaceRepresentation)=geometry_conditions(r.model)
