struct EigenFamily
    id::Any
    space::AbstractSpace
    name::Symbol
    observables::Tuple
    eigenvalues::Tuple
    validator::Any
    normalized::Bool
    kind::Symbol
    orthogonal::Bool
    convention::NormalizationConvention
    overlap_hook::Any
    notation::StateNotation
end
function EigenFamily(h::AbstractSpace, name::Symbol;
    observables=(), eigenvalues=(), validator=labels -> true,
    normalized=true, orthogonal=false,
    normalization_convention=normalized ? UnitNorm() : UnspecifiedNorm(),
    overlap_hook=(a,b) -> nothing,
    notation::StateNotation=StateNotation(qualifier=name))
    length(observables) == length(eigenvalues) ||
        throw(ArgumentError("one eigenvalue function per observable"))
    all(o -> o isa QExpr && isendo(o) && isequal(o.sig, Signature(h,h)), observables) ||
        throw(ArgumentError("family observables must act on family space"))
    return EigenFamily(uuid4(), h, name, Tuple(observables), Tuple(eigenvalues),
        validator, normalization_convention isa UnitNorm, :general, orthogonal,
        normalization_convention, overlap_hook, notation)
end

Base.isequal(a::EigenFamily,b::EigenFamily)=isequal(a.id,b.id)
Base.:(==)(a::EigenFamily,b::EigenFamily)=isequal(a,b)
Base.hash(a::EigenFamily,h::UInt)=hash(a.id,h)

eigenfamily(h::AbstractSpace, name::Symbol) = algebra(h).family_factory(h, name)
