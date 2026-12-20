abstract type AbstractMeasure end
struct CountingMeasure <: AbstractMeasure
    values::Tuple
end
CountingMeasure(xs::Union{AbstractVector,AbstractRange})=CountingMeasure(Tuple(xs))
struct ContinuousMeasure <: AbstractMeasure
    name::Symbol
end

"""A measure attached to an exact base identity; finite weights are strictly positive."""
struct BaseMeasure
    base::AbstractBase
    specification::AbstractMeasure
    kind::Symbol
    weights::Tuple
    conditions::Tuple
end
function measure_on(base::Union{PointBase,DiscreteBase},m::CountingMeasure;weights=nothing,kind=:counting,positive=true)
    kind===:counting || throw(ArgumentError("finite bases require counting measure"))
    points=base_points(base)
    length(m.values)==length(points) && allunique(m.values) && Set(m.values)==Set(points) ||
        throw(ArgumentError("counting measure must enumerate exactly this base's sites"))
    ws=weights===nothing ? Tuple(1 for _ in points) : Tuple(weights)
    length(ws)==length(m.values) || throw(ArgumentError("one weight per counting-measure site is required"))
    all(w->w isa Real && !(w isa Symbolics.Num) && isfinite(w) && w>0,ws) ||
        throw(ArgumentError("finite Hilbert sections require known strictly positive weights; null quotients are not implemented"))
    ordered=Tuple(ws[findfirst(v->isequal(v,x),m.values)] for x in points)
    BaseMeasure(base,CountingMeasure(points),:counting,ordered,())
end
function measure_on(base::ContinuousBase,m::ContinuousMeasure;kind=:declared,positive=false,weights=nothing)
    weights===nothing || throw(ArgumentError("continuous measures do not have finite site weights"))
    kind in (:declared,:lebesgue) || throw(ArgumentError("unsupported continuous measure construction"))
    kind===:lebesgue && !(base.domain===:real && base.dimension==1) &&
        throw(ArgumentError("the built-in Lebesgue convention requires an explicitly declared real line"))
    conditions=kind===:lebesgue ? () : positive ? (GeometryCondition(:positive_measure_declared,(base,m.name)),) :
        (GeometryCondition(:measure_positivity_unresolved,(base,m.name)),)
    BaseMeasure(base,m,kind,(),conditions)
end
measure_on(base::AbstractBase,m::AbstractMeasure;kwargs...)=throw(ArgumentError("measure kind is incompatible with base"))
geometry_conditions(m::BaseMeasure)=m.conditions
measure_key(m::BaseMeasure)=(m.base,m.kind,m.specification isa CountingMeasure ? m.specification.values : m.specification.name,m.weights,m.conditions)
Base.isequal(a::BaseMeasure,b::BaseMeasure)=isequal(measure_key(a),measure_key(b))
Base.:(==)(a::BaseMeasure,b::BaseMeasure)=isequal(a,b)
Base.hash(a::BaseMeasure,h::UInt)=hash(measure_key(a),h)
