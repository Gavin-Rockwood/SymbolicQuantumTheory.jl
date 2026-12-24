"""The half-integer lattice at or above the supplied lower bound."""
struct HalfIntegers{T}
    lower::T
end

HalfIntegers() = HalfIntegers(0)

struct IntegerLattice
    nonnegative::Bool
end

"""The integer lattice."""
const ℤ = IntegerLattice(false)

"""The nonnegative integer lattice."""
const ℕ₀ = IntegerLattice(true)

struct ComplexLabelDomain end

"""The finite complex scalars and formal complex scalar labels."""
const ℂ = ComplexLabelDomain()

function family_domain_accepts(::ComplexLabelDomain, value)
    value isa Number && !(value isa Bool) && belongs(value, ComplexField()) || return false
    return !is_concrete_scalar(value) || isfinite(value)
end

Base.in(value, domain::ComplexLabelDomain) = family_domain_accepts(domain, value)

function integer_lattice_residue(value)
    value = Symbolics.value(value)
    if value isa Real
        return isfinite(value) ? mod(value, 1) : nothing
    end
    TermInterface.iscall(value) || return 0
    operation = TermInterface.operation(value)
    arguments = TermInterface.arguments(value)
    if operation === (+) || operation === (-)
        residues = map(integer_lattice_residue, arguments)
        any(isnothing, residues) && return nothing
        return mod(operation(residues...), 1)
    elseif operation === (*)
        residues = map(integer_lattice_residue, arguments)
        all(residue -> residue !== nothing && iszero(residue), residues) && return 0
    end
    return nothing
end

function family_domain_accepts(domain::IntegerLattice, value)
    family_label_is_real(value) || return false
    literal = Symbolics.value(value)
    if literal isa Real
        return isfinite(literal) && isinteger(literal) &&
               (!domain.nonnegative || literal >= 0)
    end
    residue = integer_lattice_residue(value)
    return residue === nothing || iszero(residue)
end

Base.in(value, domain::IntegerLattice) =
    value isa Real && Symbolics.value(value) isa Real && family_domain_accepts(domain, value)

struct FamilyRange{L,S,U}
    lower::L
    step::S
    upper::U
    half_lattice::Bool
    terminal_lattice::Bool
end

FamilyRange(lower, step, upper) = FamilyRange(lower, step, upper, false, false)

"""
    index_range(lower, [step], upper)

Describe a discrete range with symbolic or concrete endpoints for a held
sum or product. The step must be a known nonzero integer or rational.
"""
index_range(lower, upper) = index_range(lower, 1, upper)

function index_range(lower, step, upper)
    all(family_label_is_real, (lower, upper)) ||
        throw(ArgumentError("index range endpoints must be real symbolic labels, integers or rationals"))
    stride = Symbolics.value(step)
    stride isa Union{Integer,Rational} && !(stride isa Bool) && !iszero(stride) ||
        throw(ArgumentError("an index range needs a known nonzero integer or rational step"))
    return FamilyRange(lower, stride, upper)
end

function family_label_is_real(value)
    return ((value isa Integer && !(value isa Bool)) || value isa Rational) ||
           (value isa Symbolics.Num && belongs(value, RealField()))
end

function family_domain_accepts(domain::HalfIntegers, value)
    family_label_is_real(value) && family_label_is_real(domain.lower) || return false
    twice = Symbolics.value(2 * value)
    gap = Symbolics.value(value - domain.lower)
    return (!(twice isa Real) || isinteger(twice)) && (!(gap isa Real) || gap >= 0)
end

function family_domain_accepts(domain::FamilyRange, value)
    family_label_is_real(value) && family_label_is_real(domain.lower) &&
        family_label_is_real(domain.upper) || return false
    step = Symbolics.value(domain.step)
    step isa Real && isfinite(step) && !iszero(step) ||
        throw(ArgumentError("a basis range needs a known finite nonzero step"))
    offset = Symbolics.value(value - domain.lower)
    remaining = Symbolics.value(domain.upper - value)
    if domain.half_lattice
        twice = Symbolics.value(2 * value)
        twice isa Real && !isinteger(twice) && return false
    end
    if offset isa Real
        (iszero(offset) || sign(offset) == sign(step)) && iszero(rem(offset, step)) ||
            return false
    end
    remaining isa Real || return true
    iszero(remaining) || sign(remaining) == sign(step) || return false
    span = Symbolics.value(domain.upper - domain.lower)
    if domain.terminal_lattice || (span isa Real && iszero(rem(span, step)))
        return iszero(rem(remaining, step))
    end
    return true
end

function family_domain_accepts(domain::AbstractRange, value)
    isempty(domain) && return false
    return family_domain_accepts(FamilyRange(first(domain), step(domain), last(domain)), value)
end

function family_domain_accepts(domain::Tuple, value)
    return (value isa Symbol || family_label_is_real(value)) && any(isequal(value), domain)
end

function family_domain_accepts(domain, value)
    family_label_is_real(value) || return false
    return (value in domain) === true
end

function check_family_domain(space, domain)
    if domain isa Union{IntegerLattice,HalfIntegers,ComplexLabelDomain} && finite_dimensional(space, ComplexField(), Relations())
        throw(ArgumentError("an infinite orthonormal family requires an infinite-dimensional space"))
    end
    return nothing
end

function check_family_label(space, name, domain, value; orthonormal=true)
    orthonormal && check_family_domain(space, domain)
    family_domain_accepts(domain, value) ||
        throw(ArgumentError("family label $name does not belong to its declared domain"))
    return nothing
end

function basis_domain_key(value)
    throw(ArgumentError("no structural identity for a basis domain of type $(typeof(value))"))
end

basis_domain_key(value::Union{Symbol,Number,Bool,Nothing}) = value
basis_domain_key(value::Tuple) = (:tuple, map(basis_domain_key, value))
basis_domain_key(value::IntegerLattice) = (:integers, value.nonnegative)
basis_domain_key(::ComplexLabelDomain) = (:complex_labels,)
basis_domain_key(value::HalfIntegers) = (:half_integers, basis_domain_key(value.lower))
basis_domain_key(value::FamilyRange) = (:range, basis_domain_key(value.lower), basis_domain_key(value.step),
                                       basis_domain_key(value.upper), value.half_lattice, value.terminal_lattice)
basis_domain_key(value::AbstractRange) = isempty(value) ? (:empty_range,) :
    basis_domain_key(FamilyRange(first(value), step(value), last(value)))

function basis_domain_operator(value)
    value isa Union{Function,Type} || throw(ArgumentError("basis domain operators need stable names"))
    owner, name = parentmodule(value), nameof(value)
    isdefined(owner, name) && getfield(owner, name) === value ||
        throw(ArgumentError("basis domain operators need stable names"))
    return (:operator, Base.fullname(owner), name)
end

function basis_known_dimension(space)
    native_field_kind(space) === :complex && return 1
    space isa Space || return nothing
    for property in space.properties
        property.predicate === :finite_dimensional && length(property.parameters) == 2 || continue
        field, dimension = property.parameters
        isequal(field, ComplexField()) && return dimension
    end
    return space.method === Space ? basis_known_dimension(space.underlying) : nothing
end

basis_domain_size(domain) = nothing
function basis_domain_size(domain::Tuple)
    all(domain) do label
        value = Symbolics.value(label)
        value isa Symbol || (value isa Union{Integer,Rational} && !(value isa Bool))
    end || return nothing
    return length(unique(domain))
end
basis_domain_size(domain::AbstractRange) = isempty(domain) ? 0 :
    basis_domain_size(FamilyRange(first(domain), step(domain), last(domain)))

function basis_domain_size(domain::FamilyRange)
    values = map(Symbolics.value, (domain.lower, domain.step, domain.upper))
    all(value -> value isa Union{Integer,Rational}, values) || return nothing
    lower, step, upper = map(big, values)
    iszero(step) && return nothing
    domain.half_lattice && !isinteger(2 * lower) && return 0
    offset = (upper - lower) // step
    domain.terminal_lattice && !isinteger(offset) && return 0
    return offset < 0 ? 0 : floor(BigInt, offset) + 1
end

function check_basis_size(space, domains; complete=true)
    dimension = basis_known_dimension(space)
    dimension === nothing && return nothing
    sizes = map(basis_domain_size, domains)
    any(isnothing, sizes) && return nothing
    size = prod(big, sizes)
    if complete ? size != dimension : size > dimension
        throw(ArgumentError("the orthonormal family size is incompatible with the Hilbert space dimension"))
    end
    return nothing
end
