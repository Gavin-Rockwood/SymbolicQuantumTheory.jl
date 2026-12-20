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
    function FockSpace(h::AbstractSpace,statistics::Symbol)
        statistics in (:boson,:fermion) || throw(ArgumentError("unknown Fock statistics; use an explicit supported exchange policy"))
        new(h,statistics)
    end
end
FockSpace(h::AbstractSpace; statistics=:boson) = FockSpace(h, statistics)
struct SectorSpace <: AbstractSpace
    parent::AbstractSpace
    label::Any
end
