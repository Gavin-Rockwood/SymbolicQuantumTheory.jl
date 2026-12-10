spacekey(h::ContinuousSpace) = (:represented,h.id)
algebra(h::ContinuousSpace) = h.algebra
spacekey(h::HilbertSpace) = (:represented, h.id)
spacekey(h::FiberSpace) = (:fiber, h.bundle.id, h.site)
spacekey(h::TensorSpace) = (:tensor, map(spacekey, h.factors))
spacekey(h::SectionSpace) = (:section, h.bundle.id)
spacekey(h::FockSpace) = (:fock, spacekey(h.oneparticle), h.statistics)
spacekey(h::SectorSpace) = (:sector, spacekey(h.parent), h.label)
Base.isequal(a::AbstractSpace,b::AbstractSpace) = isequal(spacekey(a),spacekey(b))
Base.:(==)(a::AbstractSpace,b::AbstractSpace) = isequal(a,b)
Base.hash(a::AbstractSpace,h::UInt) = hash(spacekey(a),h)
algebra(h::HilbertSpace) = h.algebra
algebra(h::FiberSpace) = h.bundle.algebra
algebra(h::SectionSpace) = h.bundle.algebra
algebra(h::FockSpace) = h.statistics === :boson ? boson_algebra() : Algebra()
algebra(h::AbstractSpace) = Algebra()
dimension(h::HilbertSpace) = h.dimension
dimension(h::FiberSpace) = h.bundle.dimension
dimension(h::AbstractSpace) = nothing

state_dimension(h::FiberSpace)=h.bundle.dimension
state_dimension(h::SectionSpace)=state_dimension(section_model(h.bundle))
function state_dimension(h::TensorSpace)
    ds=map(state_dimension,h.factors)
    all(d->d isa Integer,ds) ? prod(ds) : nothing
end
state_dimension(::AbstractSpace)=nothing
