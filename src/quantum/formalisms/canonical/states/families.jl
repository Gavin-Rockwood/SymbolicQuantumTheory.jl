struct DeclaredBasisFamily{F,D<:NamedTuple} <: Function
    check_labels::F
    index_domains::D
    reference::BasisFamilyReference
    space::AbstractSpace
    states::Union{Nothing,AbstractSpace}
    signature::Union{Nothing,Signature}
    properties::Tuple{Vararg{Property}}
    normalized::Bool
    orthonormal::Bool
end

function DeclaredBasisFamily(check_labels, reference, space;
                             kind=:basis, normalized=false, orthonormal=false, pairing=nothing,
                             index_domains=NamedTuple())
    kind in (:basis, :family, :eigenfamily) || throw(ArgumentError("unknown state family kind $kind"))
    reference = BasisFamilyReference(reference.namespace, reference.declaration, reference.name,
                                     reference.schema, kind)
    properties = kind === :eigenfamily ? (Nonzero(),) : ()
    if kind !== :basis && (normalized || orthonormal)
        properties = (properties..., Normalized())
    end
    orthonormal = kind === :basis || orthonormal
    normalized = normalized || orthonormal
    choices = pairing_choices(space)
    if pairing !== nothing || length(choices) == 1 && satisfies(space, Hilbert(only(choices))) &&
       isequal(only(choices).field, ComplexField())
        states = Kets(space; pairing)
        signature = default_signature(states)
        data = normalize_map_properties(identity, states, signature, properties)
        return DeclaredBasisFamily(check_labels, index_domains, reference, space, states, signature,
                                   data, normalized, orthonormal)
    end
    return DeclaredBasisFamily(check_labels, index_domains, reference, space, nothing, nothing,
                               properties, normalized, orthonormal)
end

function (family::DeclaredBasisFamily)(labels...)
    applicable(family.check_labels, labels...) ||
        throw(ArgumentError("family $(family.reference.name) requires $(length(family.reference.schema)) indices"))
    family.check_labels(labels...)
    check_ket_indices(labels)
    states = family.states === nothing ? Kets(family.space) : family.states
    signature = family.signature === nothing ? default_signature(states) : family.signature
    return QExpr(Map(identity, (BasisKetLabel(family.reference, labels),), states, signature, family.properties))
end

function basis_ket_matches(family::DeclaredBasisFamily, map, value, labels)
    label = only(map.arguments)
    label isa BasisKetLabel && isequal(basis_reference(label), family.reference) || return false
    applicable(family.check_labels, labels...) || return false
    family.states === nothing && return isequal(family(labels...), value)
    isequal(map.properties, family.properties) && isequal(map.space, family.states) &&
        isequal(map.signature, family.signature) || return false
    family.check_labels(labels...)
    check_ket_indices(labels)
    return true
end

function exact_family_root(value::Union{Integer,Rational})
    value >= 0 || throw(DomainError(value, "a real square root needs a nonnegative radicand"))
    num, den = numerator(value), denominator(value)
    a, b = isqrt(num), isqrt(den)
    if a * a == num && b * b == den
        return isone(b) ? a : a // b
    end
    return Symbolics.Num(SymbolicUtils.term(sqrt, value; type=Real))
end

function exact_family_root(value::Symbolics.Num)
    literal = Symbolics.value(value)
    return literal isa Union{Integer,Rational} ? exact_family_root(literal) : sqrt(value)
end

exact_family_root(value) = sqrt(value)

# A zero transition weight agrees with the zero ket before a shifted label
# is constructed. This uses the same scalar zero check as core arithmetic.
apply_family_weight(weight, target) = is_additive_zero(weight) ? 0 : weight * target()

basis_ket_matches(family, map, value, labels) =
    applicable(family, labels...) && isequal(family(labels...), value)

function checked_eigenvalue(value, selfadjoint)
    value isa ScalarValue && belongs(value, ComplexField()) ||
        throw(ArgumentError("an eigenvalue law must return a complex scalar"))
    selfadjoint && condition_status(Assumption(value, Membership(RealField()))) === Contradicted &&
        throw(ArgumentError("an eigenvalue of a self-adjoint operator must be real"))
    return value
end
