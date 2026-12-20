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

"""
    ket(name::Symbol, space; normalized=true, eigenvalues=())

Declare a fresh named ket, optionally with a tuple of `observable => value`
pairs. Equal printed names do not identify the same state.
"""
function ket(name::Symbol, space::AbstractSpace; normalized=true, eigenvalues=())
    if !isempty(eigenvalues)
        pairs = Tuple(eigenvalues)
        all(p -> p isa Pair && last(p) isa Number, pairs) ||
            throw(ArgumentError("expected observable => scalar pairs"))
        observables = map(first, pairs)
        allunique(observables) || throw(ArgumentError("duplicate observable"))
        projections = ntuple(i -> (values...) -> values[i], length(pairs))
        family = EigenFamily(space, name; observables, eigenvalues=projections,
                             normalized, notation=StateNotation(show_name=true))
        return family(map(last, pairs)...)
    end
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

ket(h::AbstractSpace, name::Symbol, labels...; kwargs...) = eigenfamily(h, name)(labels...; kwargs...)
bra(h::AbstractSpace, name::Symbol, labels...; kwargs...) = adjoint(ket(h, name, labels...; kwargs...))
