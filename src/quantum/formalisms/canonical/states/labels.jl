struct BasisFamilyReference
    namespace::Tuple{Vararg{Symbol}}
    declaration::Symbol
    name::Symbol
    schema::Tuple
    kind::Symbol
end

BasisFamilyReference(namespace, declaration, name, schema) =
    BasisFamilyReference(namespace, declaration, name, schema, :basis)

basis_reference_key(reference::BasisFamilyReference) =
    (reference.namespace, reference.declaration, reference.name, reference.schema, reference.kind)

Base.isequal(a::BasisFamilyReference, b::BasisFamilyReference) =
    a === b || isequal(basis_reference_key(a), basis_reference_key(b))
Base.:(==)(a::BasisFamilyReference, b::BasisFamilyReference) = isequal(a, b)
Base.hash(reference::BasisFamilyReference, seed::UInt) = hash(basis_reference_key(reference), seed)

struct BasisKetLabel
    reference::BasisFamilyReference
    indices::Tuple
end

basis_reference(label::BasisKetLabel) = label.reference
basis_name(label::BasisKetLabel) = label.reference.name
basis_indices(label::BasisKetLabel) = label.indices

Base.isequal(a::BasisKetLabel, b::BasisKetLabel) =
    a === b || (isequal(a.reference, b.reference) && isequal(a.indices, b.indices))
Base.:(==)(a::BasisKetLabel, b::BasisKetLabel) = isequal(a, b)
Base.hash(label::BasisKetLabel, seed::UInt) = hash(label.indices, hash(label.reference, seed))

function check_ket_indices(label::Tuple)
    isempty(label) && throw(ArgumentError("an indexed ket needs at least one index"))
    all(index -> index isa Union{Symbol,Integer,Rational,Symbolics.Num} ||
                 family_domain_accepts(ℂ, index), label) ||
        throw(ArgumentError("ket indices must be symbols or finite or symbolic scalar labels"))
    return nothing
end

canonical_basis_label_certified(value) = true

function canonical_basis_label_certified(label::BasisKetLabel)
    return basis_reference(label).kind === :basis &&
           all(canonical_basis_label_certified, basis_indices(label))
end
