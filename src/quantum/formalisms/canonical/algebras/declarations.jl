"""
    HilbertSpace(name; dimension=nothing, field=ComplexField(), pairing=:standard)

Declare a Hilbert space with its selected pairing. A supplied finite dimension
establishes completeness. Omitting the dimension declares completeness directly.
"""
function HilbertSpace(name::Symbol; dimension=nothing, field=ComplexField(),
                      pairing=:standard, properties=())
    declarations = dimension === nothing ? properties :
                   (properties..., FiniteDimensional(field, dimension))
    return InnerProductSpace(VectorSpace(name, field), pairing;
                             properties=declarations, complete=dimension === nothing)
end

"""Declare a self-adjoint operator for the selected Hilbert pairing."""
function observable(name::Symbol, space::AbstractSpace; properties=(), pairing=nothing)
    data = canonical_pairing(space, pairing, Relations())
    return operator(name, space; properties=(properties..., SelfAdjoint(data)), pairing=data)
end

const CANONICAL_ALGEBRA_GROUPS = (:operators, :families, :operator_families, :derived)
const CANONICAL_ALGEBRA_RESERVED_NAMES =
    (:space, :I, :products, :actions, :commutators, :adjoints, :traces, :identities, :order, :core,
     CANONICAL_ALGEBRA_GROUPS..., QALGEBRA_PRIVATE_FIELDS...)

quantum_factory_scalar(::Type{CanonicalQuantumMechanics}, value) =
    value isa ScalarValue && belongs(value, ComplexField())

function renamed_quantum_special_space(::Type{CanonicalQuantumMechanics}, space, name)
    native_field_kind(space) === :complex || return nothing
    return HilbertSpace(name; dimension=1, pairing=pairing_data(space))
end

function validate_quantum_members(::Type{CanonicalQuantumMechanics}, members)
    (haskey(members, :I) || any(group -> haskey(group, :I), members)) &&
        throw(ArgumentError("quantum algebra member I conflicts with an algebra property"))
    all(expression -> expression isa CanonicalExpr,
        (values(members.operators)..., values(members.derived)...)) ||
        throw(ArgumentError("an algebra namespace requires unbound quantum expressions"))
    all(family -> family isa Function, members.families) ||
        throw(ArgumentError("an algebra namespace requires unbound basis functions"))
    all(family -> family isa DeclaredOperatorFamily, get(members, :operator_families, (;))) ||
        throw(ArgumentError("an operator family namespace requires declared operator families"))
    return nothing
end

"""
    QAlgebra([space]; products=(), actions=(), commutators=(), adjoints=(), traces=(), identities=(), order=())

Keep ordered quantum rules and their corresponding core rules. Premises on a
`RewriteRule` stay local and are required before either representation is used.
Formal adjoint pairs declare an involution of the local operators.
Trace pairs assert the ordinary scalar trace of an entire local operator.
Identity equations identify explicitly declared local expressions.
The optional `@order a' a` declaration lists operators in preferred product
order. The ordered tuple is available as `algebra.order` on each instance.
On an algebra returned by `@algebra`, access each declared member by name or
through the grouped named tuples `.operators`, `.operator_families`, `.families`,
and `.derived`. Operator families bind their result to the local algebra.
These properties bind their members to the local algebra when accessed.
An algebra with a space also provides `.I`, the identity operator on that space.
Call a declaration as `algebra(:name)` or `algebra(space)` to rebuild it
for another system. Keywords can override scalar coefficients captured by
the declaration.
"""
function QAlgebra{CanonicalQuantumMechanics}(space::Union{Nothing,AbstractSpace}=nothing;
        products=(), actions=(), commutators=(), adjoints=(), traces=(), identities=(), order=(),
        operators::NamedTuple=(;), families::NamedTuple=(;), operator_families::NamedTuple=(;),
        derived::NamedTuple=(;), factory=nothing)
    return QAlgebra{CanonicalQuantumMechanics}(space, (; products, actions, commutators, adjoints, traces, identities, order),
                                               (; operators, families, operator_families, derived), factory)
end

QAlgebra(space::Union{Nothing,AbstractSpace}=nothing; kwargs...) =
    QAlgebra{CanonicalQuantumMechanics}(space; kwargs...)

function checked_quantum_order(order, space)
    order isa Tuple || throw(ArgumentError("an algebra's order must be a tuple of operators"))
    for entry in order
        entry isa CanonicalExpr && entry.algebra === nothing ||
            throw(ArgumentError("order entries must be unbound local operators"))
        atom = entry.method === adjoint ? only(entry.arguments) : entry
        atom isa CanonicalExpr && atom.method === identity ||
            throw(ArgumentError("order entries must be atomic operators or their adjoints"))
        value = only(atom.arguments)
        role = value isa CanonicalLeaf ? canonical_role(value) : nothing
        role isa OperatorRole && value.method === identity &&
            (space === nothing || isequal(role.system, space)) ||
            throw(ArgumentError("order entries must be local operator symbols"))
    end
    allunique(order) || throw(ArgumentError("order entries must be distinct"))
    return order
end

"""Construct the indexed ket from a declared basis on an algebra instance."""
function ket(data, algebra::QAlgebra{CanonicalQuantumMechanics}; basis)
    families = getfield(algebra, :_members).families
    family = basis isa Symbol ? get(families, basis, nothing) : nothing
    family isa DeclaredBasisFamily && family.reference.kind === :basis ||
        throw(ArgumentError("the algebra has no declared basis named $(repr(basis))"))
    labels = data isa Tuple ? data : (data,)
    return getproperty(algebra, basis)(labels...)
end

function canonical_local_identity(value)
    space = getfield(value, :space)
    space === nothing && throw(ArgumentError("an algebra without a space has no local identity"))
    return bind_algebra(operator(identitymap(space)), value)
end

@inline function Base.getproperty(value::QAlgebra{CanonicalQuantumMechanics}, name::Symbol)
    name === :space && return getfield(value, :space)
    # A runtime member name should not trigger inference of identitymap.
    name === :I && return Base.inferencebarrier(canonical_local_identity)(value)::CanonicalExpr
    name === :order && return map(entry -> bind_algebra(entry, value), getfield(value, :_rules).order)
    if name in (:products, :actions, :commutators, :adjoints, :traces, :identities)
        return getfield(getfield(value, :_rules), name)::Tuple
    elseif name === :core
        return getfield(getfield(value, :_properties), :core)::Algebra
    elseif name in CANONICAL_ALGEBRA_GROUPS
        members = getfield(getfield(value, :_members), name)::NamedTuple
        return map(member -> bind_quantum_member(member, value), members)
    end
    # The heterogeneous declaration table is runtime data. Keep its values out of caller inference.
    return Base.inferencebarrier(quantum_member_property)(value, name)
end

function Base.propertynames(value::QAlgebra{CanonicalQuantumMechanics}, private::Bool=false)
    names = invoke(propertynames, Tuple{QAlgebra,Bool}, value, private)
    return getfield(value, :space) === nothing ? names : (names..., :I)
end
