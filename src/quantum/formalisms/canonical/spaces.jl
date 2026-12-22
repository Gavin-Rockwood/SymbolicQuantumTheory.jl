abstract type CanonicalRole <: AbstractStructure end

struct KetRole <: CanonicalRole
    system::AbstractSpace
    pairing::InnerProductStructure
end

struct BraRole <: CanonicalRole
    system::AbstractSpace
    pairing::InnerProductStructure
end

struct OperatorRole <: CanonicalRole
    system::AbstractSpace
    pairing::InnerProductStructure
end

struct RestrictedOperatorRole <: CanonicalRole
    system::AbstractSpace
    pairing::InnerProductStructure
end

struct ScalarArrowRole <: CanonicalRole end

canonical_role(::AbstractSpace) = nothing
canonical_role(space::Space{<:CanonicalRole}) = only(space.structures)

function Base.show(io::IO, space::Space{<:CanonicalRole})
    role = canonical_role(space)
    if role isa ScalarArrowRole
        print(io, "End(ℂ)")
        return
    end
    name = role isa KetRole ? "Kets" : role isa BraRole ? "Bras" :
           role isa OperatorRole ? "Operators" : "RestrictedOperators"
    print(io, name, '(')
    show(io, role.system)
    if length(pairing_choices(role.system)) > 1
        print(io, ", ")
        show(io, role.pairing.label)
    end
    print(io, ')')
end

function canonical_pairing(space::AbstractSpace, selection, relations)
    data = pairing_data(space, selection)
    isequal(data.field, ComplexField()) && satisfies(space, Hilbert(data), relations) ||
        throw(ArgumentError("canonical quantum mechanics requires a complex Hilbert space"))
    return data
end

"""The distinguished space of kets in a complex Hilbert space."""
function Kets(space::AbstractSpace; pairing=nothing, relations=Relations())
    data = canonical_pairing(space, pairing, relations)
    return canonical_ket_space(space, data)
end

function canonical_ket_space(space, data)
    base = BoundedHom(ComplexField(), ComplexField(), space; target_pairing=data)
    return Space(base, KetRole(space, data))
end

"""The distinguished space of continuous bras in a complex Hilbert space."""
function Bras(space::AbstractSpace; pairing=nothing, relations=Relations())
    data = canonical_pairing(space, pairing, relations)
    return canonical_bra_space(space, data)
end

function canonical_bra_space(space, data)
    return Space(continuous_dual(space, data), BraRole(space, data))
end

"""The distinguished space of everywhere-defined complex-linear operators."""
function Operators(space::AbstractSpace; pairing=nothing, relations=Relations())
    data = canonical_pairing(space, pairing, relations)
    return canonical_operator_space(space, data)
end

function canonical_operator_space(space, data)
    return Space(End(ComplexField(), space), OperatorRole(space, data))
end

scalar_arrow_space() = Space(End(ComplexField(), ComplexField()), ScalarArrowRole())

canonical_map(map::Map, space; properties=map.properties) =
    Map(map.method, map.arguments, space, map.signature, properties)

function function_space_membership(map::Map, space::Space{<:CanonicalRole},
                                   data::HomSpace, relations::Relations)
    return islinear(map, data.field, relations)
end

function function_space_membership(map::Map, space::Space{<:CanonicalRole},
                                   data::BoundedHomSpace, relations::Relations)
    return islinear(map, data.hom.field, relations) &&
           isbounded(map, relations; source_pairing=data.source_pairing,
                     target_pairing=data.target_pairing)
end

"""The shorthand for an isometric ket."""
Normalized() = Property(:normalized)

function expand_map_declaration(space::Space, property::Property)
    property.predicate === :normalized &&
        throw(ArgumentError("normalization shorthand requires a ket space"))
    return (property,)
end

function expand_map_declaration(space::Space{KetRole}, property::Property)
    isequal(property, Normalized()) || return (property,)
    data = canonical_role(space)
    return (Isometry(pairing_data(ComplexField()), data.pairing),)
end

function additional_map_property(space::Space{KetRole}, map, property, relations)
    if isequal(property, Nonzero())
        if map.method === identity && length(map.arguments) == 1
            label = only(map.arguments)
            label isa BasisKetLabel && canonical_basis_label_certified(label) && return true
        end
        return satisfies(map, Normalized(), relations)
    end
    isequal(property, Normalized()) || return false
    if map.method === (*)
        coefficient, operand, field = scale_components(map)
        if isequal(field, ComplexField()) && unit_modulus(coefficient, relations)
            return satisfies(operand, Normalized(), relations)
        end
    end
    data = canonical_role(space)
    return satisfies(map, Isometry(pairing_data(ComplexField()), data.pairing), relations)
end

function operator_role_space(map, target, data, relations)
    role = canonical_role(map.space)
    role isa OperatorRole && isequal(role.pairing, data) && return map.space
    bounded = bounded_data(map.space)
    if bounded !== nothing && isequal((data, data), (bounded.source_pairing, bounded.target_pairing))
        return Space(map.space, OperatorRole(target, data))
    end
    return Operators(target; pairing=data, relations)
end

function require_basis_instance(basis)
    basis === nothing || throw(ArgumentError("select a named basis using its algebra instance, not a Hilbert space"))
    return nothing
end

function ket(name::Symbol, space::AbstractSpace; properties=(), pairing=nothing, basis=nothing)
    require_basis_instance(basis)
    states = Kets(space; pairing)
    return QExpr(CanonicalAtom(identity, (name,), states, default_signature(states), properties))
end

"""Declare a ket with an ordered tuple of symbolic or numeric indices."""
function ket(label::Tuple, space::AbstractSpace; properties=(), pairing=nothing, basis=nothing)
    require_basis_instance(basis)
    check_ket_indices(label)
    states = Kets(space; pairing)
    return QExpr(CanonicalAtom(identity, (label,), states, default_signature(states), properties))
end

function bra(name::Symbol, space::AbstractSpace; properties=(), pairing=nothing)
    states = Bras(space; pairing)
    return QExpr(CanonicalAtom(identity, (name,), states, default_signature(states), properties))
end

function operator(name::Symbol, space::AbstractSpace; properties=(), pairing=nothing)
    operators = Operators(space; pairing)
    return QExpr(CanonicalAtom(identity, (name,), operators, default_signature(operators), properties))
end

function operator(map::Map; pairing=nothing, relations=Relations())
    role = canonical_role(map.space)
    if role isa Union{OperatorRole,RestrictedOperatorRole}
        return QExpr(map)
    end
    target = codomain(map)
    isequal(domain_ambient(domain(map)), target) &&
        islinear(map, ComplexField(), relations) ||
        throw(ArgumentError("the map must be a complex-linear operator on one Hilbert space"))
    data = canonical_pairing(target, pairing, relations)
    space = has_restricted_domain(map) ?
        Space(map.space, RestrictedOperatorRole(target, data)) :
        operator_role_space(map, target, data, relations)
    return QExpr(canonical_map(map, space))
end

"""
    basis_vector(space, index; pairing)

Choose a vector of a symbolic orthonormal basis for the selected pairing.
Its basis label is meaningful only in that pairing.
"""
function basis_vector(space::AbstractSpace, index::Integer; pairing=nothing)
    !(index isa Bool) && index >= 1 || throw(ArgumentError("a basis index starts at one"))
    data = canonical_pairing(space, pairing, Relations())
    isequal(space, ComplexField()) && index != 1 &&
        throw(ArgumentError("the scalar field is one dimensional"))
    layer = space
    while layer isa Space
        for prop in layer.properties
            if prop.predicate === :finite_dimensional && length(prop.parameters) == 2 &&
               isequal(first(prop.parameters), data.field) && index > last(prop.parameters)
                throw(ArgumentError("basis index exceeds the declared dimension"))
            end
        end
        layer = layer.underlying
    end
    return Point(basis_vector, (space, Int(index), data), space, ())
end

function basis_pairing_value(left::Point, right::Point, space, pairing)
    left.method === basis_vector && right.method === basis_vector || return nothing
    a, i, p = left.arguments
    b, j, q = right.arguments
    isequal(a, space) && isequal(b, space) && isequal(p, pairing) && isequal(q, pairing) ||
        return nothing
    return delta(i, j)
end

function ket_vector_atom(vector, space, pairing, properties)
    result_space = Kets(space; pairing)
    belongs(vector, space) || throw(ArgumentError("ket vector must belong to its Hilbert space"))
    data = canonical_role(result_space)
    declarations = properties
    basis_unit = vector isa Point && basis_pairing_value(vector, vector, space, data.pairing) === 1
    if basis_unit
        declarations = (declarations..., Normalized())
    end
    if !basis_unit && any(property -> property.predicate in (:normalized, :isometry), declarations)
        norm_square = if vector isa Number && is_concrete_scalar(vector)
            abs2(vector)
        elseif is_additive_zero(vector)
            0
        else
            native_pairing(vector, vector, space, data.pairing, Relations())
        end
        if norm_square isa Number && is_concrete_scalar(norm_square) && !isone(norm_square)
            throw(ArgumentError("the supplied vector has a known norm different from one"))
        end
    end
    return CanonicalAtom(ket_from_vector, (vector,), result_space,
                         default_signature(result_space), declarations)
end

ket_from_vector(vector, space, pairing, properties) =
    realize_atom(ket_vector_atom(vector, space, pairing, properties))

"""Construct the ket sending a scalar to that scalar times the supplied vector."""
function ket(vector::Point, space::AbstractSpace=vector.space; pairing=nothing, properties=(), basis=nothing)
    require_basis_instance(basis)
    return QExpr(ket_vector_atom(vector, space, pairing, properties))
end

function ket(vector::Number, space::AbstractSpace=ComplexField(); pairing=nothing, properties=(), basis=nothing)
    require_basis_instance(basis)
    unit = is_concrete_scalar(vector) && isone(abs(vector))
    declarations = unit ? (properties..., Normalized()) : properties
    return QExpr(ket_vector_atom(vector, space, pairing, declarations))
end

function evaluation_reduction(::typeof(ket_from_vector), map, scalar, relations)
    vector = only(map.arguments)
    return evaluate(scalar_multiplication(codomain(map), canonical_role(map.space).pairing),
                    (scalar, vector), relations)
end

function evaluation_reduction(::typeof(identity), map::Map, scalar, relations)
    role = canonical_role(map.space)
    role isa KetRole && !is_scalar_unit(scalar) || return nothing
    vector = evaluate(map, 1, relations)
    return evaluate(scalar_multiplication(role.system, role.pairing), (scalar, vector), relations)
end

rebuild_constructed(::typeof(ket_from_vector), map::Map, arguments, relations) =
    ket_from_vector(only(arguments), codomain(map), canonical_role(map.space).pairing, map.properties)

function show_constructed(io::IO, ::typeof(basis_vector), value::Point)
    print(io, "e", value.arguments[2])
end

function show_constructed(io::IO, ::typeof(ket_from_vector), value::Map)
    print(io, '|')
    show(io, only(value.arguments))
    print(io, '⟩')
end
