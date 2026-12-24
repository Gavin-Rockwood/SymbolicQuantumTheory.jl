# An eigenstate adds laws only to the operator's original local declaration.
# Keep this provenance separate from general algebra extensions (with_family).
struct EigenScope
    parent::Union{Nothing,CanonicalAlgebra}
    declarations::Tuple
end

function eigen_scope(algebra)
    factory = algebra === nothing ? nothing : getfield(algebra, :_factory)
    return factory isa EigenScope ? factory : EigenScope(algebra, ())
end

function extend_eigen_declaration(algebra, space, declaration)
    scope = eigen_scope(algebra)
    for previous in scope.declarations
        isequal(previous.key, declaration.key) || continue
        comparison = compare_eigen_laws(previous, declaration)
        comparison === :same && return algebra
        comparison === :compatible && continue
        throw(ArgumentError("conflicting declarations for the same eigenstate family"))
    end
    factory = EigenScope(scope.parent, (scope.declarations..., declaration))
    actions = declaration.actions
    family = declaration.family
    families = algebra === nothing ? (;) : getfield(algebra, :_members).families
    if family !== nothing && (algebra === nothing || !hasproperty(algebra, family.reference.name))
        families = merge(families, NamedTuple{(family.reference.name,)}((family,)))
    end
    return algebra === nothing ? QAlgebra(space; actions, families, factory) :
           with_state_rules(algebra, space, actions; families, factory)
end

function merge_eigen_declarations(left, right)
    a, b = eigen_scope(left), eigen_scope(right)
    isempty(a.declarations) && isempty(b.declarations) && return nothing
    (a.parent === b.parent || (a.parent !== nothing && b.parent !== nothing &&
                               same_quantum_binding(a.parent, b.parent))) || return nothing
    isempty(a.declarations) && return right
    return foldl(b.declarations; init=left) do scope, declaration
        extend_eigen_declaration(scope, left.space, declaration)
    end
end

function declared_label_family(algebra, label)
    algebra === nothing && return nothing
    reference = basis_reference(label)
    family = get(getfield(algebra, :_members).families, reference.name, nothing)
    family isa DeclaredBasisFamily && isequal(family.reference, reference) && return family
    # Different observables can use the same printed family name.
    for item in eigen_scope(algebra).declarations
        item.family !== nothing && isequal(item.key, reference) && return item.family
    end
    return nothing
end

function eigen_reference(name, operator, axes, namespace)
    parent = eigen_scope(operator.algebra).parent
    scope = parent === nothing ? nothing : quantum_algebra_identity(parent)
    identity = (strip_quantum_scope(operator), scope)
    schema = isempty(axes) ? ((:unindexed, identity),) :
             map(axis -> (:spectral, identity, axis), axes)
    return BasisFamilyReference(family_namespace(namespace), name, name, schema, :eigenfamily)
end

# The operation carries scope and observable identity. Its arguments are the
# actual symbolic labels, so Symbolics substitution works even at literal n.
struct EigenvalueSymbol <: Function
    reference::BasisFamilyReference
    operator::CanonicalExpr
    name::Symbol
end
Base.nameof(op::EigenvalueSymbol) = op.name
Base.show(io::IO, op::EigenvalueSymbol) = print(io, op.name)
SymbolicUtils.promote_symtype(::EigenvalueSymbol, args...) = Real
(op::EigenvalueSymbol)(labels...) =
    Symbolics.Num(SymbolicUtils.term(op, map(Symbolics.value, labels)...; type=Real))

struct InferredEigenvalue
    real::EigenvalueSymbol
    imaginary::Union{Nothing,EigenvalueSymbol}
end

function (law::InferredEigenvalue)(labels...)
    value = law.real(labels...)
    return law.imaginary === nothing ? value : complex(value, law.imaginary(labels...))
end

function inferred_eigenvalue(operator, reference;
                             selfadjoint=permitted(operator, SelfAdjoint(), Relations()), qualified=false)
    name = reference.name
    if qualified
        label = operator.method === identity ? canonical_label(only(operator.arguments)) : nothing
        label isa Symbol && (name = Symbol(name, :_, label))
    end
    part(key) = EigenvalueSymbol(reference, operator, key)
    return selfadjoint ? InferredEigenvalue(part(name), nothing) :
           InferredEigenvalue(part(Symbol(:Re_, name)), part(Symbol(:Im_, name)))
end

# Explicit laws such as E + n*ω are templates in the selected labels. Keep
# all other scalars free. A value independent of the labels may be degenerate.
struct IndexedEigenvalue
    value
    labels::Tuple
end

eigen_label_variable(x) = x isa Symbolics.Num && SymbolicUtils.issym(Symbolics.value(x))

function (law::IndexedEigenvalue)(labels...)
    replacements = Dict(x => y for (x, y) in zip(law.labels, labels)
                        if eigen_label_variable(x) && !isequal(x, y))
    return isempty(replacements) ? law.value : substitute_sum_scalars(law.value, replacements)
end

# A literal label declares only that level, whereas a symbolic argument
# supplies a template. Never generalize a known E(2) to all other levels.
eigen_law_applies(build, labels) = true
function eigen_law_applies(build::StandaloneEigenvalue{IndexedEigenvalue}, labels)
    return all(eigen_label_variable(x) || isequal(x, y) for (x, y) in zip(build.callback.labels, labels))
end

function compare_eigen_laws(a, b)
    isequal(a.law, b.law) && return :same
    a.family === nothing && return :conflict
    isequal(a.law[1:3], b.law[1:3]) || return :conflict
    f, g = last(a.law), last(b.law)
    f isa IndexedEigenvalue && g isa IndexedEigenvalue || return :conflict
    # Compare the two rules on their common labels, independently of
    # dummy-variable spelling. Disjoint concrete members can coexist.
    shared = map(f.labels, g.labels) do x, y
        eigen_label_variable(x) && return y
        eigen_label_variable(y) || isequal(x, y) ? x : nothing
    end
    any(isnothing, shared) && return :compatible
    isequal(f(shared...), g(shared...)) || return :conflict
    covers = all(eigen_label_variable(x) || isequal(x, y) for (x,y) in zip(f.labels, g.labels))
    return covers ? :same : :compatible
end

struct EigenLabelSet
    reference::BasisFamilyReference
    position::Int
end

struct IndexedEigenCheck
    arity::Int
end
function (check::IndexedEigenCheck)(labels...)
    length(labels) == check.arity || throw(ArgumentError("wrong number of eigenstate labels"))
end

function bind_eigenfamily(family, operator, eigen)
    raw = strip_quantum_scope(operator)
    actions = basis_rules(family.space, family, ((raw, eigen, true),))
    key = family.reference
    law = (family.normalized, family.orthonormal, family.completeness, eigen.callback)
    scope = extend_eigen_declaration(operator.algebra, family.space, (; key, family, actions, law))
    return BoundQuantumFamily(family, scope)
end

function indexed_eigenket(name, operator, value, index, law;
                          normalized, orthonormal, completeness, namespace)
    raw, map, role = law
    labels = index isa Tuple ? index : (index,)
    check_ket_indices(labels)
    reference = eigen_reference(name, operator, ntuple(_ -> :abstract, length(labels)), namespace)
    names = length(labels) == 1 ? (:n,) : ntuple(i -> Symbol(:n, i), length(labels))
    domains = NamedTuple{names}(ntuple(i -> EigenLabelSet(reference, i), length(labels)))
    family = DeclaredBasisFamily(IndexedEigenCheck(length(labels)), reference, role.system;
                                  kind=:eigenfamily, normalized, orthonormal, completeness,
                                  pairing=role.pairing, index_domains=domains)
    selfadjoint = permitted(map, SelfAdjoint(role.pairing), Relations())
    callback = value === nothing ? inferred_eigenvalue(raw, reference; selfadjoint) :
               IndexedEigenvalue(checked_eigenvalue(value, selfadjoint), labels)
    eigen = StandaloneEigenvalue(callback, selfadjoint)
    return bind_eigenfamily(family, operator, eigen)(labels...)
end

"""
    eigenvalue(H, state, [relations])

Return the scalar implied by an existing eigenvalue or diagonal action
law. An unspecified action on an ordinary ket does not declare a new law.
"""
function eigenvalue(operator::CanonicalExpr, state::CanonicalExpr, relations::Relations=Relations())
    quantum_role(operator, relations) === :operator && quantum_role(state, relations) === :ket ||
        throw(ArgumentError("eigenvalue requires an operator and a ket"))
    leaf = quantum_leaf(state)
    if quantum_zero_syntax(state) ||
       (leaf !== nothing && leaf.method === ket_from_vector && is_additive_zero(only(leaf.arguments)))
        throw(ArgumentError("an eigenket must be nonzero"))
    end
    application = operator * state
    factors = state.method === (*) ? state.arguments : (state,)
    context = SimplificationContext(application.algebra, relations, algebra_step_budget(1000))
    value = operator_eigenvalue(operator, factors, context.scope, relations, context.values)
    value === nothing || return value
    result = simplify_quantum(application, context)
    if result isa CanonicalExpr
        quantum_zero_syntax(result) && return 0
        weight, word = ordered_weight_and_word(result, relations)
        isequal(Tuple(word), factors) && return weight
    end
    throw(ArgumentError("the operator has no established eigenvalue on this ket"))
end
