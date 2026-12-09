abstract type AbstractMeasure end
struct CountingMeasure <: AbstractMeasure
    values::Tuple
end
CountingMeasure(xs::Union{AbstractVector,AbstractRange})=CountingMeasure(Tuple(xs))
struct ContinuousMeasure <: AbstractMeasure
    name::Symbol
end
