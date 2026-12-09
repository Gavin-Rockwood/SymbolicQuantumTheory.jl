abstract type AbstractBase end
struct PointBase <: AbstractBase end
struct DiscreteBase <: AbstractBase
    sites::Tuple
end
DiscreteBase(sites::Union{AbstractVector,AbstractRange}) = DiscreteBase(Tuple(sites))
struct ContinuousBase <: AbstractBase
    name::Symbol
end
struct Bundle
    id::UUID
    name::Symbol
    base::AbstractBase
    dimension::Any
    algebra::Algebra
end
Bundle(name::Symbol, base::AbstractBase; dimension=nothing, algebra=Algebra()) =
    Bundle(uuid4(), name, base, dimension, algebra)
struct FiberSpace <: AbstractSpace
    bundle::Bundle
    site::Any
end
function fiber(b::Bundle, site=nothing)
    b.base isa PointBase && site !== nothing && throw(ArgumentError("point base has only the nothing site"))
    b.base isa DiscreteBase && !any(s -> isequal(s, site), b.base.sites) && throw(ArgumentError("site outside bundle base"))
    FiberSpace(b, site)
end
