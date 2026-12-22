# Canonical leaves carry the declaration needed to compute on the expression.
# In particular, they do not participate in the core Map algebra.
struct CanonicalAtom
    method::Function
    arguments::Tuple
    space::AbstractSpace
    signature::Signature
    properties::Tuple{Vararg{Property}}
    conditions::Tuple

    function CanonicalAtom(method, arguments, space, signature, properties, conditions, ::Val{:prepared})
        check_defining_data(arguments)
        check_defining_data(conditions)
        return new(method, arguments, space, signature, properties, conditions)
    end
end

const CanonicalLeaf = Union{CanonicalAtom,Map}

canonical_role(atom::CanonicalLeaf) = canonical_role(atom.space)
canonical_signature(atom::CanonicalLeaf) = atom.signature

function canonical_label(atom::CanonicalLeaf)
    atom.method === identity && length(atom.arguments) == 1 || return nothing
    return only(atom.arguments)
end

function CanonicalAtom(method, arguments, space, signature, properties=(), conditions=())
    check_defining_data(method)
    check_defining_data(space)
    validate_signature(signature, domain(space))
    validate_function_signature(signature, function_structure(space))
    foreach(property -> validate_membership(space, property), properties)
    declarations = normalize_map_properties(method, space, signature, properties)
    return prepared_canonical_atom(method, arguments, space, signature, declarations, conditions)
end

prepared_canonical_atom(method, arguments, space, signature, properties=(), conditions=()) =
    CanonicalAtom(method, arguments, space, signature, properties, conditions, Val(:prepared))

check_defining_data(::CanonicalAtom) = nothing
domain(atom::CanonicalAtom) = domain(atom.space)
codomain(atom::CanonicalAtom) = codomain(atom.space)
is_identity_chain(atom::CanonicalAtom) = atom.method === identitymap
is_additive_zero(atom::CanonicalAtom) = atom.method === zero
has_restricted_domain(atom::CanonicalAtom) = !isequal(domain_ambient(domain(atom)), domain(atom))
hasprop(atom::CanonicalAtom, property::Property) = any(isequal(property), atom.properties)
expression_operands(atom::CanonicalAtom) = atom.method === identity ? () : atom.arguments
own_domain_requirements(atom::CanonicalAtom) = atom.conditions

atomic_map_identity(atom::CanonicalAtom) =
    (atom.method, atom.arguments, atom.space, atom.signature, declaration_identity(atom.properties))

function Base.isequal(left::CanonicalAtom, right::CanonicalAtom)
    left === right && return true
    isequal(left.conditions, right.conditions) || return false
    if is_identity_chain(left) && is_identity_chain(right)
        return same_endpoints(left.space, right.space)
    end
    return isequal(atomic_map_identity(left), atomic_map_identity(right))
end

function Base.isequal(atom::CanonicalAtom, map::Map)
    isempty(atom.conditions) || return false
    if is_identity_chain(atom)
        return same_endpoints(atom.space, map.space) && is_identity_chain(map)
    elseif map.method === (∘)
        ordered = composition_factors(map)
        return length(ordered) == 1 && same_endpoints(atom.space, map.space) &&
               isequal(atom, only(ordered))
    end
    return isequal(atomic_map_identity(atom), atomic_map_identity(map))
end

Base.isequal(map::Map, atom::CanonicalAtom) = isequal(atom, map)
Base.:(==)(left::CanonicalAtom, right::CanonicalLeaf) = isequal(left, right)
Base.:(==)(left::Map, right::CanonicalAtom) = isequal(left, right)

function Base.hash(atom::CanonicalAtom, seed::UInt)
    isempty(atom.conditions) || (seed = hash(atom.conditions, seed))
    identity = is_identity_chain(atom) ? (identitymap, domain(atom)) : atomic_map_identity(atom)
    return hash(identity, hash(Map, seed))
end

function rebuild_atom(atom::CanonicalAtom, arguments)
    return prepared_canonical_atom(atom.method, Tuple(arguments), atom.space, atom.signature,
                                   atom.properties, atom.conditions)
end

function canonical_zero(space::AbstractSpace; conditions=())
    data = select_vector_structure(space)
    return prepared_canonical_atom(zero, operation_arguments(space, data), space,
                                   default_signature(space), (), conditions)
end

function canonical_identity(system::AbstractSpace; pairing=nothing, relations=Relations())
    data = pairing === nothing ? canonical_pairing(system, nothing, relations) :
           pairing_data(system, pairing)
    space = canonical_operator_space(system, data)
    return prepared_canonical_atom(identitymap, (system,), space, Signature((system,)))
end

function islinear(atom::CanonicalAtom, field::AbstractSpace, relations::Relations=Relations())
    supports_scalar_field(domain(atom), field) && supports_scalar_field(codomain(atom), field) ||
        return false
    is_identity_chain(atom) && return true
    linear_declaration(atom.space, atom.signature, atom.properties, field) && return true
    return any(relations.assumptions) do entry
        choice = linear_property_field(entry.property)
        choice !== nothing && isequal(entry.subject, atom) &&
            scalar_structure_extends(domain(atom), choice, field) &&
            scalar_structure_extends(codomain(atom), choice, field)
    end
end

function selected_norms(atom::CanonicalAtom, source_pairing=nothing, target_pairing=nothing,
                        relations=Relations())
    data = bounded_data(atom.space)
    if source_pairing === nothing
        choices = data === nothing ? map_pairing_choices(atom, domain(atom), 2, relations) :
                  (data.source_pairing,)
        length(choices) == 1 || return nothing
        source_pairing = only(choices)
    end
    if target_pairing === nothing
        choices = data === nothing ? map_pairing_choices(atom, codomain(atom), 3, relations) :
                  (data.target_pairing,)
        length(choices) == 1 || return nothing
        target_pairing = only(choices)
    end
    return pairing_data(domain(atom), source_pairing), pairing_data(codomain(atom), target_pairing)
end

function operator_satisfies(atom::CanonicalAtom, property::Property, relations::Relations)
    name = property.predicate
    additional_map_property(atom.space, atom, property, relations) && return true
    if name === :idempotent
        return isempty(property.parameters) && isequal(domain(atom), codomain(atom)) &&
               (is_identity_chain(atom) || is_additive_zero(atom) ||
                operator_evidence(atom, name, nothing, nothing, relations))
    end
    name in PAIRED_OPERATOR_PROPERTIES || return false
    p, q = try
        operator_pair_data(domain(atom), codomain(atom), property)
    catch error
        error isa ArgumentError || rethrow()
        return false
    end
    !has_restricted_domain(atom) && p.field == q.field == ComplexField() &&
        islinear(atom, ComplexField(), relations) || return false
    if name in (:self_adjoint, :orthogonal_projection, :positive)
        isequal(domain(atom), codomain(atom)) && isequal(p, q) || return false
    end
    if name in (:unitary, :orthogonal_projection)
        return all(component -> operator_satisfies(atom, component, relations),
                   operator_components(property, domain(atom), codomain(atom)))
    end
    return (is_identity_chain(atom) && isequal(p, q)) ||
           (is_additive_zero(atom) && name in (:self_adjoint, :positive)) ||
           operator_evidence(atom, name, p, q, relations) ||
           (name === :self_adjoint && operator_evidence(atom, :positive, p, q, relations)) ||
           (name === :positive && operator_evidence(atom, :self_adjoint, p, q, relations) &&
            operator_satisfies(atom, Idempotent(), relations))
end

function canonical_atom_bound(atom, relations; source_pairing=nothing, target_pairing=nothing)
    norms = selected_norms(atom, source_pairing, target_pairing, relations)
    norms === nothing && return false, nothing
    p, q = norms
    field = p.field
    (islinear(atom, field, relations) || islinear(atom, RealField(), relations)) ||
        return false, nothing
    data = bounded_data(atom.space)
    established = data !== nothing && isequal(norms, (data.source_pairing, data.target_pairing))
    number = is_additive_zero(atom) ? 0 : is_identity_chain(atom) && isequal(p, q) ? 1 : nothing
    for declaration in bounded_entries(atom, relations)
        valid, candidate = bounded_declaration(atom, declaration, norms)
        valid || continue
        established = true
        candidate === nothing || (number = number === nothing ? candidate : min(number, candidate))
    end
    known = operator_bound(atom, p, q, relations)
    known === nothing || (number = number === nothing ? known : min(number, known))
    established |= operator_evidence(atom, :self_adjoint, p, q, relations) ||
                   operator_evidence(atom, :positive, p, q, relations)
    return established || number !== nothing || finite_dimensional(domain(atom), field, relations), number
end

bounded_status(atom::CanonicalAtom, relations; kwargs...) = canonical_atom_bound(atom, relations; kwargs...)
isbounded(atom::CanonicalAtom, relations::Relations=Relations(); kwargs...) =
    first(canonical_atom_bound(atom, relations; kwargs...))
bound(atom::CanonicalAtom, relations::Relations=Relations(); kwargs...) =
    last(canonical_atom_bound(atom, relations; kwargs...))

function satisfies(atom::CanonicalAtom, property::Property, relations::Relations=Relations())
    property.predicate === :bounded && return satisfies_bounded(atom, property, relations)
    field = linear_property_field(property)
    field === nothing || return islinear(atom, field, relations)
    return hasprop(atom, property) || assumes(relations, atom, property) ||
           (isequal(property, Injective()) && is_identity_chain(atom)) ||
           operator_satisfies(atom, property, relations)
end

function belongs(atom::CanonicalAtom, space::AbstractSpace)
    return canonical_atom_membership(atom, space, Relations())
end

membership_evidence(atom::CanonicalAtom, space::AbstractSpace, relations) =
    canonical_atom_membership(atom, space, relations)

incompatible_membership(atom::CanonicalAtom, space::AbstractSpace) =
    is_function_space(space) && !same_endpoints(atom.space, space)

function canonical_atom_membership(atom, space, relations)
    isequal(space, atom.space) && return true
    if is_function_space(space)
        same_endpoints(atom.space, space) || return false
        isequal(space, Maps(domain(atom), codomain(atom))) && return true
        data = function_structure(space)
        if data isa BoundedHomSpace
            return islinear(atom, data.hom.field, relations) &&
                   isbounded(atom, relations; source_pairing=data.source_pairing,
                             target_pairing=data.target_pairing)
        elseif data isa HomSpace
            return islinear(atom, data.field, relations)
        end
    end
    return hasprop(atom, Membership(space))
end

function Base.show(io::IO, atom::CanonicalAtom)
    if atom.method === identitymap
        print(io, "id(")
        show(io, domain(atom))
        print(io, ')')
    else
        show_value(io, atom)
    end
end

show_constructed(io::IO, ::typeof(zero), ::CanonicalAtom) = print(io, '0')

function show_constructed(io::IO, ::typeof(ket_from_vector), atom::CanonicalAtom)
    print(io, '|')
    show(io, only(atom.arguments))
    print(io, '⟩')
end
