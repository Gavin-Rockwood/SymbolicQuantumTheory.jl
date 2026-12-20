abstract type AbstractSpace end
struct HilbertSpace <: AbstractSpace
    representation::SpaceRepresentation
end
HilbertSpace(name::Symbol;dimension=nothing,algebra=Algebra()) =
    HilbertSpace(SpaceRepresentation(abstract_hilbert_model(name;dimension);name,algebra))
HilbertSpace(m::StateSpaceModel;name=m.name,algebra=Algebra())=HilbertSpace(SpaceRepresentation(m;name,algebra))
struct ContinuousSpace <: AbstractSpace
    representation::SpaceRepresentation
    function ContinuousSpace(r::SpaceRepresentation)
        b=geometric_origin(r)
        b!==nothing && b.base isa ContinuousBase || throw(ArgumentError("continuous space requires a continuous geometric model"))
        new(r)
    end
end
ContinuousSpace(name::Symbol;algebra=canonical_algebra()) =
    ContinuousSpace(SpaceRepresentation(configuration_line_model(name);name,algebra))
function ContinuousSpace(m::StateSpaceModel;name=m.name,algebra=canonical_algebra())
    m.geometry!==nothing && m.geometry.base isa ContinuousBase || throw(ArgumentError("continuous space requires a continuous geometric model"))
    ContinuousSpace(SpaceRepresentation(m;name,algebra))
end
space_representation(h::Union{HilbertSpace,ContinuousSpace})=getfield(h,:representation)
space_model(h::Union{HilbertSpace,ContinuousSpace})=space_model(space_representation(h))
geometric_origin(h::Union{HilbertSpace,ContinuousSpace})=geometric_origin(space_model(h))
state_dimension(h::Union{HilbertSpace,ContinuousSpace})=state_dimension(space_model(h))
geometry_conditions(h::Union{HilbertSpace,ContinuousSpace})=geometry_conditions(space_model(h))
function Base.getproperty(h::Union{HilbertSpace,ContinuousSpace},key::Symbol)
    r=getfield(h,:representation)
    key===:id && return r.id
    key===:name && return r.name
    key===:algebra && return r.algebra
    key===:dimension && return state_dimension(r)
    getfield(h,key)
end
