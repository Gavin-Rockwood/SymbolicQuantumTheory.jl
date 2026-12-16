"""
    EigenFamily(space, name; labels=nothing, observables=(), eigenvalues=(),
                actions=(), overlap_hook, action_hook, expectation_hook, ...)

Declare a family of labeled kets on `space`. `labels=Int` requires one `Int`
label. A tuple specifies one type or range per label, with `Any` accepting
any value. A single range also works. Label constraints combine with `validator`.

Each `operator => rule` pair in `actions` declares the exact action of a
same-space endomorphism on normalized members without a degeneracy label.
The rule receives the callable family followed by the labels, as in
`actions=(shift => (ket, n) -> ket(n + 1),)`. The rule returns a ket
expression or zero, or `nothing` to defer to the legacy action hook.

Each optional hook returns `nothing` when it does not apply.
`overlap_hook(a,b)` receives two kets,
`action_hook(a,k)` receives an operator and a family ket and must preserve
the product signature, and `expectation_hook(a,k)` returns a scalar.
"""
struct EigenFamily
    id::Any
    space::AbstractSpace
    name::Symbol
    observables::Tuple
    eigenvalues::Tuple
    validator::Any
    normalized::Bool
    kind::Symbol
    orthogonal::Bool
    convention::NormalizationConvention
    overlap_hook::Any
    notation::StateNotation
    action_hook::Any
    expectation_hook::Any
end
no_state_rule(a,b) = nothing

EigenFamily(id,h,name,observables,eigenvalues,validator,normalized,kind,orthogonal,convention,overlap,notation) =
    EigenFamily(id,h,name,observables,eigenvalues,validator,normalized,kind,orthogonal,convention,overlap,notation,
                no_state_rule,no_state_rule)

function family_label_domains(labels)
    domains = labels isa Tuple ? labels : (labels,)
    all(domain -> domain isa Type || domain isa AbstractRange, domains) ||
        throw(ArgumentError("labels must be a type, a range, or a tuple of types or ranges"))
    return domains
end

label_in_domain(label, domain::Type) = label isa domain
label_in_domain(label, domain::AbstractRange) = in(label, domain) === true

function validate_action_callbacks(actions)
    all(rule -> !isempty(methods(rule)), actions) ||
        throw(ArgumentError("family actions require callable rules"))
end

struct FamilyActions{Actions,Fallback}
    actions::Actions
    fallback::Fallback
end

function family_action_index(hook::FamilyActions, operator, member)
    member.normalized && member.degeneracy === nothing || return nothing
    return findfirst(pair -> isequal(first(pair), operator), hook.actions)
end

function (hook::FamilyActions)(operator, ket)
    member = ket.atom.data
    i = family_action_index(hook, operator, member)
    if i !== nothing
        rule = last(hook.actions[i])
        family, labels = member.family, member.labels
        applicable(rule, family, labels...) ||
            throw(ArgumentError("family action must accept the family followed by its labels"))
        result = rule(family, labels...)
        result === nothing || return result
    end
    return hook.fallback(operator, ket)
end

function EigenFamily(h::AbstractSpace, name::Symbol;
    observables=(), eigenvalues=(), labels=nothing, validator=labels -> true,
    normalized=true, orthogonal=false,
    normalization_convention=normalized ? UnitNorm() : UnspecifiedNorm(),
    overlap_hook=no_state_rule, actions=(), action_hook=no_state_rule, expectation_hook=no_state_rule,
    notation::StateNotation=StateNotation(qualifier=name))
    length(observables) == length(eigenvalues) ||
        throw(ArgumentError("one eigenvalue function per observable"))
    all(o -> o isa QExpr && isendo(o) && isequal(o.sig, Signature(h,h)), observables) ||
        throw(ArgumentError("family observables must act on family space"))
    if labels !== nothing
        domains = family_label_domains(labels)
        check = validator
        validator = values -> length(values) == length(domains) &&
            all(map(label_in_domain, values, domains)) && check(values) !== false
    end
    actions isa Tuple && all(pair -> pair isa Pair, actions) ||
        throw(ArgumentError("actions must be a tuple of operator => rule pairs"))
    if !isempty(actions)
        action_operators = map(first, actions)
        all(o -> o isa QExpr && isoperator(o) && isequal(o.sig, Signature(h,h)), action_operators) ||
            throw(ArgumentError("family actions require endomorphisms on the family space"))
        allunique(action_operators) || throw(ArgumentError("duplicate operator in family actions"))
        validate_action_callbacks(map(last, actions))
        action_hook = FamilyActions(actions, action_hook)
    end
    return EigenFamily(uuid4(), h, name, Tuple(observables), Tuple(eigenvalues),
        validator, normalization_convention isa UnitNorm, :general, orthogonal,
        normalization_convention, overlap_hook, notation, action_hook, expectation_hook)
end

Base.isequal(a::EigenFamily,b::EigenFamily)=isequal(a.id,b.id)
Base.:(==)(a::EigenFamily,b::EigenFamily)=isequal(a,b)
Base.hash(a::EigenFamily,h::UInt)=hash(a.id,h)


"""
    EigenFamily(O; name, eigenvalue=identity, kwargs...)
    EigenFamily(O₁, O₂, ...; name, eigenvalues, kwargs...)

Declare a callable family on the common support of the observables. Each
eigenvalue function receives the labels as positional arguments. Use `labels`
and `actions` as in `EigenFamily(space, name)`. Declarations have fresh
identities, so bind the result to reuse it. Spectral relations are assumptions
supplied by the caller.
"""
function EigenFamily(O::QExpr, others::QExpr...; name=nothing, eigenvalue=nothing,
                     eigenvalues=nothing, notation=nothing, validator=nothing, kwargs...)
    observables = (O, others...)
    all(o -> o.sig isa Signature && isoperator(o) && isendo(o) &&
             isequal(o.sig, O.sig), observables) ||
        throw(ArgumentError("observables must be endomorphisms on the same nonempty space"))
    support = O.sig.left
    h = length(support) == 1 ? only(support) : TensorSpace(support)
    if name === nothing && isempty(others) && O.atom !== nothing
        name = O.atom.name
    end
    notation === nothing && (notation = StateNotation(qualifier=name))
    if eigenvalues === nothing
        isempty(others) || throw(ArgumentError("supply eigenvalues for all observables"))
        if eigenvalue === nothing
            eigenvalue = identity
            check = validator
            validator = labels -> length(labels) == 1 && (check === nothing || check(labels) !== false)
        end
        eigenvalues = (eigenvalue,)
    elseif eigenvalue !== nothing
        throw(ArgumentError("specify either eigenvalue or eigenvalues"))
    end
    validator === nothing && (validator = labels -> true)
    EigenFamily(h, something(name, :eigen); observables, eigenvalues, notation, validator, kwargs...)
end

"""
    EigenFamily(name::Symbol; labels=nothing, actions=(;), kwargs...)

Return an [`EigenFamilyTemplate`](@ref) for an `Algebra` family entry such as
`families=(charge=EigenFamily(:charge; labels=Int),)`. When applied to a space,
the builder uses the declared generator `name` as the observable.
The default eigenvalue is the single label. `actions` is a named tuple keyed
by generator names on that same space. Rules receive the callable family and
its labels, just as for operator-based declarations.
"""
function EigenFamily(name::Symbol; labels=nothing, actions=(;), kwargs...)
    labels === nothing || family_label_domains(labels)
    actions isa NamedTuple || throw(ArgumentError("deferred actions must be a named tuple"))
    validate_action_callbacks(values(actions))
    return EigenFamilyTemplate(name, function (h)
        o = family_operator_namespace(h, name)
        observable = o[name]
        pairs = map(key -> o[key] => actions[key], keys(actions))
        return EigenFamily(observable; name, labels, actions=pairs, kwargs...)
    end)
end

(f::EigenFamily)(labels...; kwargs...) = ket(f, labels...; kwargs...)

"""Look up a declared family or ask the algebra's legacy factory."""
function eigenfamily(h::AbstractSpace, name::Symbol)
    alg = algebra(h)
    registered = haskey(alg.families, name)
    if registered
        build = alg.families[name]
        applicable(build, h) || throw(ArgumentError("family $name requires a constructor accepting a space"))
        f = build(h)
    else
        f = alg.family_factory(h, name)
    end
    f isa EigenFamily && isequal(f.space, h) ||
        throw(ArgumentError("family $name must be an EigenFamily on the requested space"))
    registered || return f
    id = (spacekey(h), name)
    isequal(f.id, id) && return f
    EigenFamily(id, h, f.name, f.observables, f.eigenvalues, f.validator, f.normalized,
                f.kind, f.orthogonal, f.convention, f.overlap_hook, f.notation,
                f.action_hook, f.expectation_hook)
end

"""Return the algebra's enumerable state families as a named tuple of callable objects."""
function eigenfamilies(h::AbstractSpace)
    names = keys(algebra(h).families)
    NamedTuple{names}(map(name -> eigenfamily(h, name), names))
end
