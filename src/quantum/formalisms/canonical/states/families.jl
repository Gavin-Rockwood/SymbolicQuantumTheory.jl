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
    completeness::Bool
end

function DeclaredBasisFamily(check_labels, reference, space;
                             kind=:basis, normalized=false, orthonormal=false, pairing=nothing,
                             index_domains=NamedTuple(), completeness=kind === :basis)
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
                                   data, normalized, orthonormal, completeness)
    end
    return DeclaredBasisFamily(check_labels, index_domains, reference, space, nothing, nothing,
                               properties, normalized, orthonormal, completeness)
end

declared_family_labels(check, labels) = labels
validate_declared_ket_indices(check, labels) = check_ket_indices(labels)

function (family::DeclaredBasisFamily)(labels...)
    applicable(family.check_labels, labels...) ||
        throw(ArgumentError("family $(family.reference.name) requires $(length(family.reference.schema)) indices"))
    family.check_labels(labels...)
    validate_declared_ket_indices(family.check_labels, labels)
    states = family.states === nothing ? Kets(family.space) : family.states
    signature = family.signature === nothing ? default_signature(states) : family.signature
    arguments = (BasisKetLabel(family.reference, declared_family_labels(family.check_labels, labels)),)
    atom = family.states === nothing ?
           CanonicalAtom(identity, arguments, states, signature, family.properties) :
           prepared_canonical_atom(identity, arguments, states, signature, family.properties)
    return QExpr(atom)
end

function basis_ket_matches(family::DeclaredBasisFamily, map, value, labels)
    label = canonical_label(map)
    label isa BasisKetLabel && isequal(basis_reference(label), family.reference) || return false
    applicable(family.check_labels, labels...) || return false
    family.states === nothing && return isequal(family(labels...), value)
    isequal(map.properties, family.properties) && isequal(map.space, family.states) &&
        isequal(canonical_signature(map), family.signature) || return false
    family.check_labels(labels...)
    validate_declared_ket_indices(family.check_labels, labels)
    return true
end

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
