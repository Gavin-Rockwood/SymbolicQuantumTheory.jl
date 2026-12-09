struct TensorSpace <: AbstractSpace
    factors::Tuple
    TensorSpace(xs) = new(boundary(xs))
end
struct SectionSpace <: AbstractSpace
    bundle::Bundle
end
struct FockSpace <: AbstractSpace
    oneparticle::AbstractSpace
    statistics::Symbol
end
FockSpace(h::AbstractSpace; statistics=:boson) = FockSpace(h, statistics)
struct SectorSpace <: AbstractSpace
    parent::AbstractSpace
    label::Any
end
