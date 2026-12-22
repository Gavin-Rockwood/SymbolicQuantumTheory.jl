struct OperatorFamilyReference
    namespace::Tuple{Vararg{Symbol}}
    declaration::Symbol
    name::Symbol
    arity::Int
end

operator_family_reference_key(ref::OperatorFamilyReference) =
    (ref.namespace, ref.declaration, ref.name, ref.arity)
Base.isequal(a::OperatorFamilyReference, b::OperatorFamilyReference) =
    isequal(operator_family_reference_key(a), operator_family_reference_key(b))
Base.hash(ref::OperatorFamilyReference, seed::UInt) =
    hash(operator_family_reference_key(ref), seed)

"""A structured label for one member of a declared operator family."""
struct OperatorFamilyLabel
    reference::OperatorFamilyReference
    indices::Tuple

    function OperatorFamilyLabel(reference::OperatorFamilyReference, indices::Tuple)
        length(indices) == reference.arity ||
            throw(ArgumentError("operator family $(reference.name) requires $(reference.arity) arguments"))
        all(index -> family_domain_accepts(ℂ, index), indices) ||
            throw(ArgumentError("operator family arguments must be finite or symbolic complex scalars"))
        return new(reference, indices)
    end
end

operator_family_name(label::OperatorFamilyLabel) = label.reference.name
operator_family_indices(label::OperatorFamilyLabel) = label.indices

Base.isequal(a::OperatorFamilyLabel, b::OperatorFamilyLabel) =
    isequal(a.reference, b.reference) && isequal(a.indices, b.indices)
Base.:(==)(a::OperatorFamilyLabel, b::OperatorFamilyLabel) = isequal(a, b)
Base.hash(label::OperatorFamilyLabel, seed::UInt) = hash(label.reference, hash(label.indices, seed))

struct DeclaredOperatorFamily{F} <: Function
    reference::OperatorFamilyReference
    parameters::Tuple{Vararg{Symbol}}
    space::AbstractSpace
    operators::AbstractSpace
    signature::Signature
    properties::Tuple{Vararg{Property}}
    check_indices::F
end

function DeclaredOperatorFamily(namespace, declaration, name, parameters, space, flags;
                                check_indices=identity, extra_properties=())
    operators = Operators(space)
    pairing = canonical_role(operators).pairing
    properties = map(flag -> flag === :hermitian ? SelfAdjoint(pairing) : Unitary(), flags)
    reference = OperatorFamilyReference(namespace, declaration, name, length(parameters))
    signature = default_signature(operators)
    declarations = normalize_map_properties(identity, operators, signature,
                                            (properties..., extra_properties...))
    return DeclaredOperatorFamily(reference, parameters, space, operators, signature, declarations,
                                  check_indices)
end

function (family::DeclaredOperatorFamily)(indices...)
    label = OperatorFamilyLabel(family.reference, family.check_indices(indices))
    space = family.operators
    return CanonicalExpr(prepared_canonical_atom(identity, (label,), space, family.signature, family.properties))
end
