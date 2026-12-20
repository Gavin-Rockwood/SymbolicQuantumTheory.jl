abstract type AbstractBase end
struct PointBase <: AbstractBase
    id::UUID
    name::Symbol
end
PointBase(;name=:point)=PointBase(uuid4(),name)
struct DiscreteBase <: AbstractBase
    id::UUID
    name::Symbol
    sites::Tuple
end
function geometry_value(x)
    x isa AbstractArray && return Tuple(geometry_value(v) for v in x)
    x isa Tuple && return map(geometry_value,x)
    x isa NamedTuple && return map(geometry_value,x)
    x isa Union{Number,Symbol,AbstractString,UUID,Nothing} && return x
    throw(ArgumentError("geometry labels must be immutable scalar or tuple data"))
end
function DiscreteBase(sites;name=:sites)
    values=Tuple(geometry_value(x) for x in sites)
    isempty(values) && throw(ArgumentError("the initial finite-base implementation requires a nonempty site set"))
    allunique(values) || throw(ArgumentError("base sites must be distinct"))
    DiscreteBase(uuid4(),name,values)
end
struct ContinuousBase <: AbstractBase
    id::UUID
    name::Symbol
    dimension::Union{Nothing,Int}
    domain::Symbol
end
function ContinuousBase(name::Symbol;dimension=nothing,domain=:unspecified)
    dimension===nothing || (dimension isa Integer && !(dimension isa Bool) && dimension>0) ||
        throw(ArgumentError("base dimension must be positive or unspecified"))
    domain in (:unspecified,:real) || throw(ArgumentError("unsupported continuous base domain"))
    domain===:real && dimension!=1 && throw(ArgumentError("a real coordinate line requires dimension=1"))
    ContinuousBase(uuid4(),name,dimension,domain)
end
Base.isequal(a::AbstractBase,b::AbstractBase)=typeof(a)===typeof(b) && a.id==b.id
Base.:(==)(a::AbstractBase,b::AbstractBase)=isequal(a,b)
Base.hash(a::AbstractBase,h::UInt)=hash((typeof(a),a.id),h)
base_dimension(::Union{PointBase,DiscreteBase})=0
base_dimension(b::ContinuousBase)=b.dimension
base_points(::PointBase)=(nothing,)
base_points(b::DiscreteBase)=b.sites
base_points(::ContinuousBase)=throw(ArgumentError("a continuous base cannot be enumerated as finite sites"))
point_status(::PointBase,x)=x===nothing ? :valid : :invalid
function point_status(b::DiscreteBase,x)
    any(v->isequal(v,x),b.sites) && return :valid
    x isa Symbolics.Num && return :unknown
    :invalid
end
function point_status(b::ContinuousBase,x)
    b.domain===:real || return :unknown
    x isa Symbolics.Num && return :unknown
    x isa Real && isfinite(x) ? :valid : :invalid
end
function check_point(b,x)
    status=point_status(b,x)
    status===:invalid && throw(ArgumentError("point is outside the declared base $(b.name)"))
    status
end
struct GeometryCondition
    kind::Symbol
    data::Tuple
end
Base.isequal(a::GeometryCondition,b::GeometryCondition)=a.kind===b.kind && isequal(a.data,b.data)
Base.:(==)(a::GeometryCondition,b::GeometryCondition)=isequal(a,b)
Base.hash(a::GeometryCondition,h::UInt)=hash((a.kind,a.data),h)
geometry_conditions(x)=()

"""Typed finite base map, or an identity on a declared continuous base."""
struct BaseMap
    source::AbstractBase
    target::AbstractBase
    images::Tuple
    identity::Bool
    conditions::Tuple
end
function BaseMap(source::AbstractBase,target::AbstractBase,images)
    points=base_points(source)
    values=Tuple(geometry_value(x) for x in images)
    length(points)==length(values) || throw(ArgumentError("one image per source point is required"))
    conditions=GeometryCondition[]
    for x in values
        check_point(target,x)===:unknown && push!(conditions,GeometryCondition(:point_membership,(target,x)))
    end
    BaseMap(source,target,values,false,Tuple(conditions))
end
domain(f::BaseMap)=f.source
codomain(f::BaseMap)=f.target
geometry_conditions(f::BaseMap)=f.conditions
identitymap(b::AbstractBase)=BaseMap(b,b,(),true,())
function apply_map(f::BaseMap,x)
    check_point(f.source,x)
    f.identity && return x
    i=findfirst(v->isequal(v,x),base_points(f.source))
    i===nothing && throw(ArgumentError("cannot evaluate a finite map at an unresolved symbolic point"))
    f.images[i]
end
function compose(g::BaseMap,f::BaseMap)
    codomain(f)==domain(g) || throw(ArgumentError("base maps have incompatible intermediate bases"))
    g.identity && return f
    f.identity && return g
    result=BaseMap(f.source,g.target,map(x->apply_map(g,x),f.images))
    BaseMap(result.source,result.target,result.images,false,Tuple(unique((f.conditions...,g.conditions...,result.conditions...))))
end
Base.adjoint(::BaseMap)=throw(ArgumentError("a geometric base map has no declared dagger"))
