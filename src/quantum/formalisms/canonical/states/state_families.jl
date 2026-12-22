family_namespace(namespace::Module) = Base.fullname(namespace)
family_namespace(namespace::Symbol) = (namespace,)
family_namespace(namespace::Tuple{Vararg{Symbol}}) = namespace

struct StandaloneFamilyCheck{D}
    space::AbstractSpace
    name::Symbol
    domain::D
    orthonormal::Bool
end

(check::StandaloneFamilyCheck)(label) =
    check_family_label(check.space, check.name, check.domain, label; orthonormal=check.orthonormal)

function standalone_family(name, space, domain, namespace, schema; kind, normalized, orthonormal, pairing)
    check_defining_data(domain)
    key = schema === nothing ? basis_domain_key(domain) : (:explicit, schema)
    check_defining_data(key)
    reference = BasisFamilyReference(family_namespace(namespace), name, name, ((:value, key),), kind)
    return standalone_family(reference, space, domain; normalized, orthonormal, pairing)
end

function standalone_family(reference::BasisFamilyReference, space, domain; normalized, orthonormal, pairing)
    if orthonormal
        check_family_domain(space, domain)
        dimension, size = basis_known_dimension(space), basis_domain_size(domain)
        dimension !== nothing && size !== nothing && size > dimension &&
            throw(ArgumentError("an orthonormal family cannot have more members than the Hilbert space dimension"))
    end
    check_label = StandaloneFamilyCheck(space, reference.name, domain, orthonormal)
    return DeclaredBasisFamily(check_label, reference, space;
                               kind=reference.kind, normalized, orthonormal, pairing)
end

function bind_standalone_family(name, space, family, actions)
    families = NamedTuple{(name,)}((family,))
    return getproperty(QAlgebra(space; families, actions=basis_rules(space, family, actions)), name)
end

"""
    StateFamily(name, space, domain; normalized=false, orthonormal=false, pairing=nothing)

Declare a callable family of indexed kets. Label membership alone supplies no
norm, overlap, or span law. An orthonormal family need not span the space.
Use `namespace` to distinguish standalone declarations and `schema` to
identify an immutable domain without a built-in structural name.
"""
function StateFamily(name::Symbol, space::AbstractSpace, domain;
                     normalized::Bool=false, orthonormal::Bool=false, pairing=nothing,
                     namespace=@__MODULE__, schema=nothing)
    family = standalone_family(name, space, domain, namespace, schema;
                               kind=:family, normalized, orthonormal, pairing)
    return bind_standalone_family(name, space, family, ())
end

function eigen_operator(operator::CanonicalExpr)
    raw = strip_quantum_scope(operator)
    map = interpret_canonical(raw, Relations()).value
    map isa CanonicalLeaf || throw(ArgumentError("an eigenvalue law needs a canonical operator"))
    role = canonical_role(map)
    role isa OperatorRole && !has_restricted_domain(map) && isempty(domain_conditions(map)) ||
        throw(ArgumentError("an eigenvalue law needs an operator defined on the full Hilbert space"))
    return raw, map, role
end

struct StandaloneEigenvalue{F}
    callback::F
    selfadjoint::Bool
end

(eigen::StandaloneEigenvalue)(label) = checked_eigenvalue(eigen.callback(label), eigen.selfadjoint)

"""
    EigenFamily(name, operator, domain, eigenvalue; normalized=false, orthonormal=false)

Declare a callable family of nonzero eigenkets for a canonical operator.
`eigenvalue(label)` supplies the scalar for the selected member. Use
`with_family` to install the law alongside an existing algebra's rules.
"""
function EigenFamily(name::Symbol, operator::CanonicalExpr, domain, eigenvalue;
                     normalized::Bool=false, orthonormal::Bool=false,
                     namespace=@__MODULE__, schema=nothing)
    raw, map, role = eigen_operator(operator)
    selfadjoint = permitted(map, SelfAdjoint(role.pairing), Relations())
    family = standalone_family(name, role.system, domain, namespace, schema;
                               kind=:eigenfamily, normalized, orthonormal, pairing=role.pairing)
    eigen = StandaloneEigenvalue(eigenvalue, selfadjoint)
    return bind_standalone_family(name, role.system, family, ((raw, eigen, true),))
end

function with_state_rules(algebra::QAlgebra, space, actions;
                          families=getfield(algebra, :_members).families, factory=nothing)
    algebra.space === nothing || isequal(algebra.space, space) ||
        throw(DimensionMismatch("a family must belong to the algebra's Hilbert space"))
    members = getfield(algebra, :_members)
    return QAlgebra(space; products=algebra.products, actions=(algebra.actions..., actions...),
                    commutators=algebra.commutators, adjoints=algebra.adjoints, traces=algebra.traces,
                    identities=get(getfield(algebra, :_rules), :identities, ()),
                    order=get(getfield(algebra, :_rules), :order, ()),
                    operators=members.operators, derived=members.derived, families,
                    operator_families=get(members, :operator_families, (;)), factory)
end

function family_operator_member(algebra, operator)
    members = getfield(algebra, :_members)
    for group in (members.operators, members.derived), (name, value) in pairs(group)
        same_quantum_rule_form(operator, value) && return name
    end
    return nothing
end

function rebuild_standalone_family(algebra, family, operator_name, eigen)
    pairing = family.states === nothing ? nothing : canonical_role(family.states).pairing
    actions = ()
    if operator_name !== nothing
        raw, map, role = eigen_operator(getproperty(algebra, operator_name))
        pairing = role.pairing
        callback = StandaloneEigenvalue(eigen.callback, permitted(map, SelfAdjoint(pairing), Relations()))
        actions = ((raw, callback, true),)
    end
    rebuilt = standalone_family(family.reference, algebra.space, family.check_labels.domain;
                               normalized=family.normalized, orthonormal=family.orthonormal, pairing)
    return bind_standalone_family(family.reference.name, algebra.space, rebuilt, actions)
end

function attached_family_factory(algebra, family, rules)
    source = getfield(algebra, :_factory)
    source isa QuantumDeclarationFactory && family.check_labels isa StandaloneFamilyCheck || return nothing
    eigenlaws = filter(rule -> rule.operator !== nothing, rules)
    length(eigenlaws) <= 1 || return nothing
    operator_name = isempty(eigenlaws) ? nothing : family_operator_member(algebra, only(eigenlaws).operator)
    eigen = isempty(eigenlaws) ? nothing : only(eigenlaws).build
    build = function (space, factory, captures)
        if eigen !== nothing && operator_name === nothing
            throw(ArgumentError("give the family operator a named or derived member before rebuilding the algebra"))
        end
        prior = QuantumDeclarationFactory(source.build, captures, factory.instance_name)
        original = build_quantum_declaration(CanonicalQuantumMechanics, prior, space)
        return with_family(original, rebuild_standalone_family(original, family, operator_name, eigen))
    end
    return QuantumDeclarationFactory(build, source.captures, source.instance_name)
end

"""
    with_family(algebra, family)

Return a new instance with the family's rules and all members rebound.
Access operators and the added family on the returned instance.
"""
function with_family(algebra::QAlgebra{CanonicalQuantumMechanics}, member::BoundQuantumFamily)
    family = member.family
    family isa DeclaredBasisFamily || throw(ArgumentError("expected a declared state family"))
    name = family.reference.name
    existing = getfield(algebra, :_members).families
    haskey(existing, name) && throw(ArgumentError("the algebra already declares a family named $name"))
    rules = filter(rule -> rule isa BasisActionRule && rule.family === family, member.algebra.actions)
    families = merge(existing, NamedTuple{(name,)}((family,)))
    return with_state_rules(algebra, family.space, rules; families,
                            factory=attached_family_factory(algebra, family, rules))
end

"""
    eigenket(name, operator, value; normalized=false, properties=())
    eigenket(state, operator, value)

Declare a nonzero named eigenket or attach an eigenvalue to an existing ket
with nonzero evidence. The returned ket carries the eigenvalue rule.
"""
function eigenket(name::Symbol, operator::CanonicalExpr, value;
                  normalized::Bool=false, properties::Tuple{Vararg{Property}}=())
    law = eigen_operator(operator)
    role = last(law)
    declarations = normalized ? (properties..., Nonzero(), Normalized()) : (properties..., Nonzero())
    state = ket(name, role.system; pairing=role.pairing, properties=declarations)
    return bind_eigenket(state, operator.algebra, value, law)
end

eigenket(state::CanonicalExpr, operator::CanonicalExpr, value) =
    bind_eigenket(state, operator.algebra, value, eigen_operator(operator))

function bind_eigenket(state, operator_scope, value, law)
    raw_operator, operator_map, role = law
    raw_state = strip_quantum_scope(state)
    state_map = interpret_canonical(raw_state, Relations()).value
    ket_role = state_map isa CanonicalLeaf ? canonical_role(state_map) : nothing
    ket_role isa KetRole || throw(ArgumentError("an eigenket needs a canonical ket"))
    isequal(ket_role.system, role.system) && isequal(ket_role.pairing, role.pairing) ||
        throw(DimensionMismatch("the operator and ket must use the same Hilbert pairing"))
    isempty(domain_conditions(state_map)) ||
        throw(ArgumentError("the ket must have an established domain"))
    status = condition_status(Assumption(state_map, Nonzero()))
    (is_additive_zero(state_map) || status === Contradicted) &&
        throw(ArgumentError("an eigenket must be nonzero"))
    if status !== Established || state_map.method !== identity
        norm = squared_norm(raw_state)
        concrete = norm isa Number && is_concrete_scalar(norm)
        concrete && iszero(norm) && throw(ArgumentError("an eigenket must be nonzero"))
        (status === Established || satisfies(state_map, Normalized()) ||
         (concrete && isfinite(norm) && isreal(norm) && real(norm) > 0)) ||
            throw(ArgumentError("an existing eigenket needs evidence that it is nonzero"))
    end

    eigenvalue = checked_eigenvalue(value, permitted(operator_map, SelfAdjoint(role.pairing), Relations()))
    rhs = is_additive_zero(eigenvalue) ? 0 : eigenvalue * raw_state
    actions = (raw_operator * raw_state => rhs,)
    scope = merge_quantum_algebra(state.algebra, operator_scope)
    scope = quantum_algebra_for(scope, role.system)
    algebra = scope === nothing ? QAlgebra(role.system; actions) : with_state_rules(scope, role.system, actions)
    return bind_algebra(raw_state, algebra)
end
