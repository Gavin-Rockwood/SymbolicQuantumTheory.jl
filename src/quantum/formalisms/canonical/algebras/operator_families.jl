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

function finite_real_operator_index(value)
    value isa Real && !(value isa Bool) || return false
    literal = Symbolics.value(value)
    return literal isa Real ? isfinite(literal) : belongs(value, RealField())
end

function checked_operator_index_domain(domain)
    if domain isa FamilyRange
        stride = Symbolics.value(domain.step)
        family_label_is_real(domain.lower) && family_label_is_real(domain.upper) &&
            finite_real_operator_index(domain.lower) && finite_real_operator_index(domain.upper) &&
            stride isa Union{Integer,Rational} && !(stride isa Bool) && !iszero(stride) ||
            throw(ArgumentError("operator index ranges require real endpoints and an exact nonzero step"))
    elseif domain isa AbstractRange
        eltype(domain) <: Union{Integer,Rational} && !(eltype(domain) <: Bool) &&
            !iszero(step(domain)) ||
            throw(ArgumentError("operator index ranges require integer or rational labels and a nonzero step"))
    elseif domain isa Tuple
        all(value -> finite_real_operator_index(value) && is_concrete_scalar(value), domain) &&
            allunique(value -> iszero(value) ? 0 : value, domain) ||
            throw(ArgumentError("operator index tuples must contain distinct finite real labels"))
    elseif domain isa HalfIntegers
        family_label_is_real(domain.lower) && finite_real_operator_index(domain.lower) ||
            throw(ArgumentError("half-integer operator index domains require a finite real lower bound"))
    elseif !(domain isa Union{IntegerLattice,Symbol})
        throw(ArgumentError("unsupported operator index domain"))
    end
    return domain
end

function validate_operator_index(index, domain)
    domain === nothing && return index
    finite_real_operator_index(index) ||
        throw(ArgumentError("operator indices must be finite or symbolic real labels"))
    allowed = if domain isa Symbol
        true
    elseif domain isa Tuple
        !isempty(domain) && (!is_concrete_scalar(index) || any(label -> label == index, domain))
    elseif domain isa FamilyRange
        span = Symbolics.value(domain.upper - domain.lower)
        nonempty = !(span isa Real) || iszero(span) || sign(span) == sign(Symbolics.value(domain.step))
        nonempty && family_domain_accepts(domain, index)
    elseif domain isa IntegerLattice && !is_concrete_scalar(index)
        true
    elseif domain isa AbstractRange && isempty(domain)
        false
    else
        family_domain_accepts(domain, index)
    end
    allowed || throw(ArgumentError("operator index $index is outside its declared domain"))
    return index
end

struct OperatorIndexCheck
    domains::Tuple
end

function (check::OperatorIndexCheck)(indices)
    length(indices) == length(check.domains) ||
        throw(ArgumentError("operator family requires $(length(check.domains)) arguments"))
    return map(validate_operator_index, indices, check.domains)
end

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

Base.getindex(family::BoundQuantumFamily{<:DeclaredOperatorFamily{OperatorIndexCheck}}, indices...) =
    family(indices...)
