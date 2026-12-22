"""The ordered commutator `A*B - B*A`."""
commutator(left::QExpr{F}, right::QExpr{F}) where {F} = left * right - right * left

"""The ordered anticommutator `A*B + B*A`."""
anticommutator(left::QExpr{F}, right::QExpr{F}) where {F} = left * right + right * left

struct QuantumDeclarationFactory{B,C<:NamedTuple}
    build::B
    captures::C
    instance_name::Union{Nothing,Symbol}
end

QuantumDeclarationFactory(build, captures) = QuantumDeclarationFactory(build, captures, nothing)

check_quantum_factory_capture(value::Module) = nothing
check_quantum_factory_capture(value) = check_defining_data(value)

function build_quantum_declaration(::Type{F}, factory::QuantumDeclarationFactory, space; kwargs...) where {F}
    captures = factory.captures
    for (name, value) in kwargs
        haskey(captures, name) ||
            throw(ArgumentError("the quantum declaration has no captured coefficient $name"))
        original = getfield(captures, name)
        quantum_factory_scalar(F, original) && quantum_factory_scalar(F, value) ||
            throw(ArgumentError("the override for $name must replace a scalar with a scalar"))
        check_quantum_factory_capture(value)
    end
    updated = isempty(kwargs) ? factory :
              QuantumDeclarationFactory(factory.build, merge(captures, (; kwargs...)), factory.instance_name)
    return updated.build(space, updated, updated.captures)
end

function renamed_quantum_space(formalism, space::Space, name::Symbol)
    if space.method === identity
        return Space(name; properties=space.properties)
    elseif (replacement = renamed_quantum_special_space(formalism, space, name)) !== nothing
        return replacement
    elseif space.method === Space
        carrier = renamed_quantum_space(formalism, space.underlying, name)
        return Space(carrier, space.structures; properties=space.properties)
    elseif space.method === renamed_quantum_space
        return renamed_quantum_space(formalism, space.underlying, name)
    end
    return Space(renamed_quantum_space, (name, space), space, space.properties, space.structures)
end

renamed_quantum_space(formalism, space, name::Symbol) =
    throw(ArgumentError("supply the target space explicitly for this space construction"))

renamed_quantum_special_space(formalism, space, name) = nothing
quantum_factory_scalar(formalism, value) = value isa ScalarValue

struct BoundQuantumFamily{F,A} <: Function
    family::F
    algebra::A
end

(value::BoundQuantumFamily)(labels...) = bind_algebra(value.family(labels...), value.algebra)

"""
    QAlgebra{F}([space]; rules=(;), members=(;), factory=nothing)

Bind ordered rule categories and named member groups for formalism `F`.
Each group is a named tuple. Member access binds expressions and family
results to this instance.
"""
struct QAlgebra{F<:QuantumFormalism} <: QuantumAlgebraContext
    space::Union{Nothing,AbstractSpace}
    _rules::NamedTuple
    _properties::NamedTuple
    _prepared
    _members::NamedTuple
    _factory

    function QAlgebra{F}(space::Union{Nothing,AbstractSpace}, rules::NamedTuple,
                         members::NamedTuple, factory) where {F<:QuantumFormalism}
        check_quantum_members(F, members)
        check_quantum_rule_formalisms(F, rules)
        compiled = compile_quantum_algebra(F, space, rules)
        properties = get(compiled, :properties, (;))
        validate_quantum_namespace(members, compiled.rules, properties)
        return new{F}(space, compiled.rules, properties, compiled.prepared, members, factory)
    end
end

function QAlgebra{F}(space::Union{Nothing,AbstractSpace}=nothing;
                     rules::NamedTuple=(;), members::NamedTuple=(;), factory=nothing,
                     rule_categories...) where {F<:QuantumFormalism}
    return QAlgebra{F}(space, merge(rules, (; rule_categories...)), members, factory)
end

"""
    compile_quantum_algebra(::Type{F}, space, rules)

Validate the declaration's system and ordered rule categories. Return
`(; rules, prepared)` with normalized categories and private compiled data.
An optional `properties` named tuple exposes additional public data.
"""
compile_quantum_algebra(formalism, space, rules) =
    throw(ArgumentError("quantum algebra rules are unavailable for this formalism"))

validate_quantum_members(formalism, members) = nothing

const QALGEBRA_PRIVATE_FIELDS = (:_rules, :_properties, :_prepared, :_members, :_factory)

function check_quantum_members(formalism, members)
    all(group -> group isa NamedTuple, members) ||
        throw(ArgumentError("quantum algebra member groups require named tuples"))
    for group in members, value in group
        value isa QExpr && (!(value isa QExpr{formalism}) || value.algebra !== nothing) &&
            throw(ArgumentError("an algebra namespace requires unbound quantum expressions of its formalism"))
        value isa BoundQuantumFamily &&
            throw(ArgumentError("an algebra namespace requires unbound basis functions"))
    end
    validate_quantum_members(formalism, members)
    check_defining_data(members)
    return nothing
end

function validate_quantum_namespace(members, rules, properties)
    all(category -> category isa Tuple, rules) ||
        throw(ArgumentError("quantum algebra rule categories require ordered tuples"))
    names = (:space, keys(rules)..., keys(properties)..., QALGEBRA_PRIVATE_FIELDS...,
             keys(members)..., (name for group in members for name in keys(group))...)
    allunique(names) || throw(ArgumentError("quantum algebra member and property names must be distinct"))
    return nothing
end

function Base.getproperty(value::QAlgebra, name::Symbol)
    name === :space && return getfield(value, :space)
    rules = getfield(value, :_rules)
    haskey(rules, name) && return getfield(rules, name)
    properties = getfield(value, :_properties)
    haskey(properties, name) && return getfield(properties, name)
    return quantum_member_property(value, name)
end

function quantum_member_property(value::QAlgebra, name::Symbol)
    members = getfield(value, :_members)
    if haskey(members, name)
        return map(member -> bind_quantum_member(member, value), getfield(members, name))
    end
    for group in members
        haskey(group, name) && return bind_quantum_member(getfield(group, name), value)
    end
    return getfield(value, name)
end

function Base.propertynames(value::QAlgebra, private::Bool=false)
    members = getfield(value, :_members)
    public_names = (:space, keys(getfield(value, :_rules))..., keys(getfield(value, :_properties))...,
                    keys(members)..., (name for group in members for name in keys(group))...)
    return private ? (public_names..., :_members, :_factory) : public_names
end

quantum_algebra_identity(value::QAlgebra) =
    (typeof(value), value.space, getfield(value, :_rules), getfield(value, :_members))

function (algebra::QAlgebra{F})(space::AbstractSpace; kwargs...) where {F}
    factory = getfield(algebra, :_factory)
    factory isa QuantumDeclarationFactory ||
        throw(ArgumentError("this quantum algebra has no declaration to rebuild for a space"))
    rebound = isequal(algebra.space, space) ? factory : QuantumDeclarationFactory(factory.build, factory.captures)
    return rebuild_quantum_declaration(F, rebound, space; kwargs...)
end

function (algebra::QAlgebra{F})(name::Symbol; kwargs...) where {F}
    factory = getfield(algebra, :_factory)
    factory isa QuantumDeclarationFactory ||
        throw(ArgumentError("this quantum algebra has no declaration to rebuild under a new name"))
    named = QuantumDeclarationFactory(factory.build, factory.captures, name)
    return rebuild_quantum_declaration(F, named, renamed_quantum_space(F, algebra.space, name); kwargs...)
end

function (algebra::QAlgebra{F})(; kwargs...) where {F}
    factory = getfield(algebra, :_factory)
    if factory isa QuantumDeclarationFactory
        return rebuild_quantum_declaration(F, factory, algebra.space; kwargs...)
    elseif factory isa RuleAlgebraFactory
        result = factory(; kwargs...)
        result isa QAlgebra{F} ||
            throw(ArgumentError("overrides must preserve the quantum formalism"))
        return result
    end
    isempty(kwargs) && return algebra
    throw(ArgumentError("this quantum algebra has no reusable declaration or rule block"))
end

function rebuild_quantum_declaration(::Type{F}, factory, space; kwargs...) where {F}
    result = build_quantum_declaration(F, factory, space; kwargs...)
    result isa QAlgebra{F} ||
        throw(ArgumentError("rebuilding must preserve the quantum formalism"))
    return result
end

bind_algebra(expr::QExpr{F}, algebra::QAlgebra{F}) where {F} = bind_quantum_scope(expr, algebra)

function bind_quantum_scope(expr::QExpr{F}, algebra::QuantumAlgebraContext) where {F}
    scope = merge_quantum_algebra(expr.algebra, algebra)
    return expr.algebra === scope ? expr : QExpr{F}(expr.method, expr.arguments, scope)
end

bind_quantum_member(value::QExpr, algebra::QAlgebra) = bind_algebra(value, algebra)
bind_quantum_member(value::Function, algebra::QAlgebra) = BoundQuantumFamily(value, algebra)
bind_quantum_member(value, algebra::QAlgebra) = value

Base.isequal(left::QAlgebra, right::QAlgebra) =
    isequal(quantum_algebra_identity(left), quantum_algebra_identity(right))
Base.:(==)(left::QAlgebra, right::QAlgebra) = isequal(left, right)
Base.hash(value::QAlgebra, seed::UInt) = hash(quantum_algebra_identity(value), hash(QAlgebra, seed))

function same_quantum_binding(left::QAlgebra, right::QAlgebra)
    left === right && return true
    a, b = getfield(left, :_factory), getfield(right, :_factory)
    return a isa QuantumDeclarationFactory && b isa QuantumDeclarationFactory &&
           a.build === b.build && isequal(left.space, right.space) && isequal(left, right)
end

function merge_quantum_algebra(left::QAlgebra{F}, right::QAlgebra{F}) where {F}
    same_quantum_binding(left, right) && return left
    throw(ArgumentError("quantum expressions belong to different local algebras"))
end

function quantum_algebra_space_name(value::QAlgebra)
    factory = getfield(value, :_factory)
    if factory isa QuantumDeclarationFactory && factory.instance_name !== nothing
        return string(factory.instance_name)
    end
    space = value.space
    current = space
    while current isa Space
        if current.method === identity && length(current.arguments) == 1 &&
           only(current.arguments) isa Symbol
            return string(only(current.arguments))
        end
        current = current.underlying
    end
    return space === nothing ? nothing : string(nameof(typeof(space)))
end

function Base.show(io::IO, value::QAlgebra{F}) where {F}
    space = quantum_algebra_space_name(value)
    counts = (Pair(string(name), length(entries))
              for section in (getfield(value, :_members), getfield(value, :_rules))
              for (name, entries) in pairs(section) if !isempty(entries))
    print(io, "QAlgebra{", nameof(F), "}(")
    delimiter = ""
    if space !== nothing
        print(io, replace(space, '\n' => ' ', '\r' => ' ', '\t' => ' '))
        delimiter = ", "
    end
    for (index, (name, count)) in enumerate(counts)
        if index > 8
            print(io, delimiter, "…")
            break
        end
        print(io, delimiter, replace(name, '\n' => ' ', '\r' => ' ', '\t' => ' '), '=', count)
        delimiter = ", "
    end
    print(io, ')')
end

algebra_constructor(::QExpr{F}) where {F} = QAlgebra{F}

function algebra_constructor(entries::Union{Tuple,AbstractVector})
    for value in entries
        value isa QExpr && return algebra_constructor(value)
    end
    return Algebra
end

function check_quantum_rule_formalisms(formalism, rules)
    for category in rules
        check_rule_formalism(formalism, category)
    end
    return nothing
end

function check_rule_formalism(formalism, entry::Union{Pair,RewriteRule})
    lhs, rhs, _ = quantum_rule_parts(entry)
    check_rule_formalism(formalism, lhs)
    check_rule_formalism(formalism, rhs)
    return nothing
end

check_rule_formalism(formalism, value) = nothing
function check_rule_formalism(formalism, value::QExpr)
    value isa QExpr{formalism} ||
        throw(ArgumentError("quantum rules must preserve the quantum formalism"))
    return nothing
end

function check_rule_formalism(formalism, values::Union{Tuple,AbstractVector})
    foreach(value -> check_rule_formalism(formalism, value), values)
    return nothing
end

quantum_rule_parts(rule::Pair) = (first(rule), last(rule), ())
quantum_rule_parts(rule::RewriteRule) = (rule.from, rule.to, rule.premises)
quantum_rule_parts(rule) = throw(ArgumentError("a quantum rule must be a Pair or a RewriteRule"))

quantum_entries(entries::Tuple) = entries
quantum_entries(entry::Union{Pair,RewriteRule}) = (entry,)
quantum_entries(entries) = throw(ArgumentError("supply an ordered tuple of quantum rules"))

# Package assembly can select an unqualified declaration vocabulary.
default_quantum_algebra(formalism) = (nothing, _ -> false)

function algebra_declaration(caller::Module, name, arguments...)
    default, section = default_quantum_algebra(QAlgebra)
    return quantum_algebra_declaration(caller, name, arguments, default, section)
end
