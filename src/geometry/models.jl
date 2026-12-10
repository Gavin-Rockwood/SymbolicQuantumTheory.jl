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
function section_model(b::Bundle;regularity=:formal)
    regularity in (:formal,:continuous,:smooth) || throw(ArgumentError("use hilbert_sections for L2 sections"))
    n=b.base isa ContinuousBase || b.dimension===nothing ? nothing : length(base_points(b.base))*b.dimension
    a=AnalyticStructure(regularity,:none,nothing,:none,:unspecified)
    o=MapObject(b.context,(:sections,b.id,regularity),Symbol("Γ",b.name),nothing)
    cs=(geometry_conditions(b)...,GeometryCondition(:section_regularity_declared,(regularity,)))
    StateSpaceModel(o,o.name,:sections,b,a,n,cs)
end
function hilbert_sections(b::Bundle;measure,regularity=:L2,operator_domain=:unspecified)
    measure isa BaseMeasure && measure.base==b.base || throw(ArgumentError("measure must belong to the exact bundle base"))
    regularity===:L2 || throw(ArgumentError("Hilbert section construction currently supports L2 only"))
    b.fiber_model.pairing!==:none && b.context.dagger || throw(ArgumentError("Hilbert sections require an explicit positive fiber pairing and dagger context"))
    any(c->c.kind===:measure_positivity_unresolved,measure.conditions) && throw(ArgumentError("declare a positive measure before constructing Hilbert sections"))
    finite=!(b.base isa ContinuousBase)
    n=finite && b.dimension!==nothing ? length(base_points(b.base))*b.dimension : nothing
    complete=finite && b.fiber_model.pairing===:standard && b.triviality===:trivial && n!==nothing
    a=AnalyticStructure(:L2,b.fiber_model.pairing,measure,complete ? :finite_complete : :declared,operator_domain)
    o=MapObject(b.context,(:hilbert_sections,b.id,measure_key(measure),operator_domain),Symbol("L²",b.name),nothing)
    cs=(geometry_conditions(b)...,geometry_conditions(measure)...,
        (complete ? () : (GeometryCondition(:hilbert_completion_declared,()),))...,
        (operator_domain===:unspecified ? () : (GeometryCondition(:operator_domain_declared,(operator_domain,)),))...)
    StateSpaceModel(o,o.name,:hilbert_sections,b,a,n,cs)
end
function abstract_hilbert_model(name::Symbol;dimension=nothing)
    dimension isa Integer && (dimension isa Bool || dimension<=0) && throw(ArgumentError("dimension must be positive"))
    ctx=MapContext(name;linear=true,dagger=true,monoidal=true)
    StateSpaceModel(MapObject(ctx,name),name,:abstract_hilbert,nothing,
        AnalyticStructure(:unspecified,:declared,nothing,:declared,:unspecified),dimension,
        (GeometryCondition(:abstract_hilbert_declared,()),))
end
function point_hilbert_model(name::Symbol;dimension,context=nothing)
    b=Bundle(name,PointBase();fiber_model=FiberModel(dimension;pairing=:standard),role=:local_state,triviality=:trivial,context)
    hilbert_sections(b;measure=measure_on(b.base,CountingMeasure((nothing,))))
end
function configuration_line_model(name::Symbol;context=nothing)
    base=ContinuousBase(Symbol(name,"_coordinate");dimension=1,domain=:real)
    b=Bundle(name,base;fiber_model=FiberModel(1;pairing=:standard),role=:wavefunction,triviality=:trivial,context)
    m=hilbert_sections(b;measure=measure_on(base,ContinuousMeasure(:dx);kind=:lebesgue),operator_domain=:Schwartz)
    o=MapObject(m.object.context,(:configuration_line,m.object.key),m.name,nothing)
    StateSpaceModel(o,m.name,:configuration_line,m.geometry,m.analytic,:infinite,
        (m.conditions...,GeometryCondition(:canonical_units,(:dimensionless,))))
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
