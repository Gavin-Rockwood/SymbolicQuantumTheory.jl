"""Kind of an algebraic structure with a group operation."""
abstract type GroupStructure <: AbstractStructure end

"""Kind of a vector structure, including its additive group."""
abstract type VectorSpaceStructure <: GroupStructure end

"""Kind of a vector structure with an associative bilinear product."""
abstract type AlgebraStructure <: VectorSpaceStructure end

struct VectorData <: VectorSpaceStructure
    field::AbstractSpace
    label
end

"""Declare vector space data over a field, with an optional distinguishing label."""
function VectorSpaceStructure(field::AbstractSpace, label=nothing)
    is_scalar_field(field) || throw(ArgumentError("expected a scalar field"))
    return VectorData(field, label)
end

"""Data for a scalar field and its vector structure over itself."""
struct FieldStructure <: VectorSpaceStructure
    kind::Symbol
end

"""The real scalar field."""
RealField() = Space(Space(:ℝ), FieldStructure(:real))

"""The complex scalar field."""
ComplexField() = Space(Space(:ℂ), FieldStructure(:complex))

is_scalar_field(::AbstractSpace) = false
is_scalar_field(space::Space) = hasstructure(space, FieldStructure)

native_field_kind(::AbstractSpace) = nothing
function native_field_kind(space::Space)
    is_scalar_field(space) || return nothing
    return structure(space, FieldStructure).kind
end

field_extends(field, required) = isequal(field, required) ||
    (isequal(field, ComplexField()) && isequal(required, RealField()))

scalar_point_inclusion(::AbstractSpace, ::AbstractSpace) = false
scalar_point_inclusion(source::Space{FieldStructure}, target::Space{FieldStructure}) =
    isequal(source, RealField()) && isequal(target, ComplexField())

function scalar_membership(value::Number, field::AbstractSpace)
    kind = native_field_kind(field)
    kind === :complex && return complex_scalar_status(value)
    kind === :real || return Unresolved
    return real_scalar_status(value)
end

complex_scalar_status(::Number) = Unresolved
complex_scalar_status(::Real) = Established
function complex_scalar_status(value::Symbolics.Num)
    type = Symbolics.symtype(Symbolics.value(value))
    return (type <: Real || type <: Complex) ? Established : Unresolved
end

function complex_scalar_status(value::Complex)
    return real_scalar_status(real(value)) === Established &&
           real_scalar_status(imag(value)) === Established ? Established : Unresolved
end

real_scalar_status(value::Real) = Established
real_scalar_status(value::Number) = Unresolved
function real_scalar_status(value::Symbolics.Num)
    expression = Symbolics.value(value)
    return Symbolics.symtype(expression) <: Real ? Established : Unresolved
end

function real_scalar_status(value::Complex)
    status = scalar_nonzero_status(imag(value))
    status === Contradicted && return real_scalar_status(real(value))
    return status === Established ? Contradicted : Unresolved
end

belongs(value::Number, field::AbstractSpace) = scalar_membership(value, field) === Established

function belongs(value::ScalarQuotient, field::AbstractSpace)
    native_field_kind(field) in (:real, :complex) || return false
    return all(operand -> belongs(operand, field), value.arguments)
end

function intrinsic_condition_status(value::Number, property::Property, relations::Relations)
    membership_requirement(property) && return scalar_membership(value, only(property.parameters))
    isequal(property, Nonnegative()) && return numeric_nonnegative_status(value)
    return intrinsic_condition_status(value, property)
end

Base.show(io::IO, space::Space{FieldStructure}) = show(io, space.underlying)
