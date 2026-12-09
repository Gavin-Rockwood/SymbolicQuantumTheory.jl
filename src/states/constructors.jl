"""
    build_ket(name, space; key, normalized, convention, family=nothing,
              labels=(), degeneracy=nothing)

Shared internal construction boundary for atomic kets. Public callers choose
fresh or family-based identity and validate family labels before entering here.
Normalization metadata and the output-only signature are assembled once.
"""
function build_ket(name::Symbol, space::AbstractSpace; key, normalized::Bool,
    convention::NormalizationConvention, family=nothing, labels=(), degeneracy=nothing)
    convention isa DeltaNormalized && normalized &&
        throw(ArgumentError("generalized states cannot be unit normalized"))
    effective_convention = normalized ? UnitNorm() :
        (convention isa DeltaNormalized ? convention : UnspecifiedNorm())
    common = (normalized=normalized, convention=effective_convention)
    if family === nothing
        kind = :ket
        data = common
    else
        kind = :eigenket
        data = merge(common, (family=family, labels=Tuple(labels), degeneracy=degeneracy))
    end
    atom = QAtomic(kind, key, name, data)
    return raw(:atom, (), Signature(space, ()); atom)
end

"""Declare a fresh named ket; equal printed names do not identify the same state."""
function ket(name::Symbol, space::AbstractSpace; normalized=true)
    convention = normalized ? UnitNorm() : UnspecifiedNorm()
    return build_ket(name, space; key=uuid4(), normalized, convention)
end

"""Construct a reproducible family member after validating its labels."""
function ket(family::EigenFamily, labels...; degeneracy=nothing, normalized=family.normalized)
    family.validator(labels) === false && throw(ArgumentError("labels violate family constraints"))
    key = (family.id, labels, degeneracy)
    return build_ket(family.name, family.space; key, normalized,
        convention=family.convention, family, labels, degeneracy)
end

"""Construct the adjoint of a named ket or a labeled eigenfamily member."""
bra(name::Symbol, space::AbstractSpace; kwargs...) = adjoint(ket(name, space; kwargs...))
bra(family::EigenFamily, labels...; kwargs...) = adjoint(ket(family, labels...; kwargs...))
