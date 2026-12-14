"""
    EigenFamily(space, name; observables=(), eigenvalues=(), overlap_hook,
                action_hook, expectation_hook, ...)

Declare a family of labeled kets on `space`. Each optional hook returns
`nothing` when it does not apply. `overlap_hook(a,b)` receives two kets,
`action_hook(a,k)` receives an operator and a family ket and must preserve
the product signature, and `expectation_hook(a,k)` returns a scalar.
"""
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
    action_hook::Any
    expectation_hook::Any
end
no_state_rule(a,b) = nothing

EigenFamily(id,h,name,observables,eigenvalues,validator,normalized,kind,orthogonal,convention,overlap,notation) =
    EigenFamily(id,h,name,observables,eigenvalues,validator,normalized,kind,orthogonal,convention,overlap,notation,
                no_state_rule,no_state_rule)

function EigenFamily(h::AbstractSpace, name::Symbol;
    observables=(), eigenvalues=(), validator=labels -> true,
    normalized=true, orthogonal=false,
    normalization_convention=normalized ? UnitNorm() : UnspecifiedNorm(),
    overlap_hook=no_state_rule, action_hook=no_state_rule, expectation_hook=no_state_rule,
    notation::StateNotation=StateNotation(qualifier=name))
    length(observables) == length(eigenvalues) ||
        throw(ArgumentError("one eigenvalue function per observable"))
    all(o -> o isa QExpr && isendo(o) && isequal(o.sig, Signature(h,h)), observables) ||
        throw(ArgumentError("family observables must act on family space"))
    return EigenFamily(uuid4(), h, name, Tuple(observables), Tuple(eigenvalues),
        validator, normalization_convention isa UnitNorm, :general, orthogonal,
        normalization_convention, overlap_hook, notation, action_hook, expectation_hook)
end

Base.isequal(a::EigenFamily,b::EigenFamily)=isequal(a.id,b.id)
Base.:(==)(a::EigenFamily,b::EigenFamily)=isequal(a,b)
Base.hash(a::EigenFamily,h::UInt)=hash(a.id,h)

eigenfamily(h::AbstractSpace, name::Symbol) = algebra(h).family_factory(h, name)
