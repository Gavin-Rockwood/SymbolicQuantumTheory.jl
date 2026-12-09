abstract type AbstractSpace end
struct HilbertSpace <: AbstractSpace
    id::UUID
    name::Symbol
    dimension::Any
    algebra::Algebra
end
function HilbertSpace(name::Symbol; dimension=nothing, algebra=Algebra())
    dimension isa Integer && dimension <= 0 && throw(ArgumentError("dimension must be positive"))
    HilbertSpace(uuid4(), name, dimension, algebra)
end
struct ContinuousSpace <: AbstractSpace
    id::UUID
    name::Symbol
    algebra::Algebra
end
ContinuousSpace(name::Symbol; algebra=canonical_algebra()) = ContinuousSpace(uuid4(),name,algebra)
