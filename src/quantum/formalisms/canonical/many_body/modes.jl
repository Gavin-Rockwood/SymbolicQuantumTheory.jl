struct ModeSiteCheck
    count::Union{Nothing,Int}
end

function (check::ModeSiteCheck)(indices)
    length(indices) == 1 || throw(ArgumentError("a mode operator takes one site index"))
    label = only(indices)
    index = scalar_raw(label)
    if label isa Symbolics.Num && index isa SymbolicUtils.BasicSymbolic
        belongs(label, RealField()) || throw(ArgumentError("a symbolic mode site must be real"))
        return indices
    end
    index isa Integer && !(index isa Bool) ||
        throw(ArgumentError("a mode site must be an integer or a symbolic site"))
    upper = check.count === nothing ? typemax(Int) : check.count
    1 <= index <= upper || throw(ArgumentError("mode site $index is out of range"))
    return (Int(index),)
end

struct OccupationCheck
    count::Union{Nothing,Int}
    fermion::Bool
end

struct OccupationProfile
    default::Integer
    assignments::Tuple
end

Base.isequal(a::OccupationProfile, b::OccupationProfile) =
    isequal(a.default, b.default) && issetequal(a.assignments, b.assignments)
Base.:(==)(a::OccupationProfile, b::OccupationProfile) = isequal(a, b)
Base.hash(profile::OccupationProfile, seed::UInt) =
    hash(Set(profile.assignments), hash(profile.default, seed))

valid_occupation(check, n) =
    n isa Integer && !(n isa Bool) && n >= 0 && (!check.fermion || n <= 1)

function check_occupation(check, n)
    valid_occupation(check, n) || throw(ArgumentError(check.fermion ?
        "fermion occupations must be integers equal to zero or one" :
        "boson occupations must be nonnegative integers"))
    check_defining_data(n)
    return n
end

function (check::OccupationCheck)(labels...)
    check.count === nothing || length(labels) == check.count ||
        throw(ArgumentError("expected $(check.count) occupation labels"))
    foreach(n -> check_occupation(check, n), labels)
    return nothing
end

function (check::OccupationCheck)(profile::OccupationProfile)
    check_occupation(check, profile.default)
    for (index, n) in profile.assignments
        ModeSiteCheck(check.count)((index,))
        check_occupation(check, n)
    end
    return nothing
end

validate_declared_ket_indices(::OccupationCheck, labels) =
    length(labels) == 1 && only(labels) isa OccupationProfile ? nothing : check_ket_indices(labels)

function declared_family_labels(check::OccupationCheck, labels)
    length(labels) == 1 && only(labels) isa OccupationProfile && return labels
    check.count === nothing || return labels
    assignments = Tuple(i => n for (i, n) in pairs(labels) if !iszero(n))
    return (OccupationProfile(0, assignments),)
end

function occupation_profile(assignments, default, family::DeclaredBasisFamily{OccupationCheck})
    check = family.check_labels
    check_occupation(check, default)
    site_check = ModeSiteCheck(check.count)
    validated = map(assignments) do assignment
        assignment isa Pair || throw(ArgumentError("occupations must be written as site => occupation"))
        i = only(site_check((first(assignment),)))
        return i => check_occupation(check, last(assignment))
    end
    for a in eachindex(validated), b in a+1:length(validated)
        is_scalar_unit(delta(first(validated[a]), first(validated[b]))) &&
            throw(ArgumentError("a site cannot have more than one occupation assignment"))
    end
    active = Tuple(entry for entry in validated if !isequal(last(entry), default))
    if check.count !== nothing && all(entry -> first(entry) isa Int, active)
        occupations = Dict(active)
        return family(ntuple(i -> get(occupations, i, default), check.count)...)
    end
    return family(OccupationProfile(default, active))
end

const BoundOccupationFamily = BoundQuantumFamily{<:DeclaredBasisFamily{OccupationCheck}}

function (basis::BoundOccupationFamily)(assignments...; default=0)
    return bind_algebra(occupation_profile(assignments, default, basis.family), basis.algebra)
end

matrix_basis_state(basis::BoundOccupationFamily, label) =
    bind_algebra(basis.family(label...), basis.algebra)

function occupation_data(labels)
    length(labels) == 1 && only(labels) isa OccupationProfile && return only(labels)
    return OccupationProfile(0, Tuple(i => n for (i, n) in pairs(labels) if !iszero(n)))
end

function occupation_labels_certified(labels)
    profile = occupation_data(labels)
    return iszero(profile.default) && (length(profile.assignments) <= 1 ||
           all(entry -> first(entry) isa Int, profile.assignments))
end

canonical_basis_label_certified(check::OccupationProfile) = occupation_labels_certified((check,))

function declared_basis_labels_overlap(family::DeclaredBasisFamily{OccupationCheck}, left, right)
    x, y = occupation_data(left), occupation_data(right)
    if iszero(x.default) && iszero(y.default) &&
       length(x.assignments) == length(y.assignments) == 1
        i, n = only(x.assignments)
        j, m = only(y.assignments)
        return n == m ? delta(i, j) : 0
    end
    occupation_labels_certified(left) && occupation_labels_certified(right) || return nothing
    return Int(isequal(x, y))
end

mode_declaration(::Val{:fermion}) = :FermionModes
mode_declaration(::Val{:boson}) = :BosonModes
mode_ladder_name(::Val{:fermion}) = :c
mode_ladder_name(::Val{:boson}) = :a

function occupation_family(space, kind, count)
    fermion = kind isa Val{:fermion}
    axis = fermion ? (:value, (:range, 0, 1, 1, false, false)) :
                     (:value, (:integers, true))
    schema = count === nothing ? ((:occupation, :finite_support),) : ntuple(_ -> axis, count)
    reference = BasisFamilyReference((:SymbolicQuantumTheory,), mode_declaration(kind), :fock, schema)
    return DeclaredBasisFamily(OccupationCheck(count, fermion), reference, space)
end

function mode_occupation(labels, site)
    return site <= length(labels) ? labels[site] : 0
end

function mode_site(bindings)
    site = scalar_raw(bindings.site)
    return site isa Int ? site : nothing
end

function mode_occupation_state(family, labels, site, n)
    updated = site <= length(labels) ? Base.setindex(labels, n, site) :
              ntuple(i -> i == site ? n : mode_occupation(labels, i), site)
    return family(updated...)
end

zero_occupation_state(family) = CanonicalExpr(canonical_zero(family.states))

function mode_profile_index(profile, site)
    matched = findfirst(entry -> is_scalar_unit(delta(first(entry), site)), profile.assignments)
    matched === nothing || return last(profile.assignments[matched])
    all(entry -> is_additive_zero(delta(first(entry), site)), profile.assignments) || return nothing
    return profile.default
end

function mode_number_action(family, bindings, labels)
    n = mode_profile_index(occupation_data(labels), bindings.site)
    n === nothing && return nothing
    return iszero(n) ? zero_occupation_state(family) : n * family(labels...)
end

function sparse_occupation_action(kind, family, raising, site, profile)
    iszero(profile.default) && isempty(profile.assignments) || begin
        !raising && length(profile.assignments) == 1 && iszero(profile.default) || return nothing
        index, n = only(profile.assignments)
        weight = delta(site, index)
        is_additive_zero(weight) && return zero_occupation_state(family)
        shifted = n - one(n)
        state = occupation_profile((index => shifted,), 0, family)
        amplitude = kind isa Val{:fermion} ? 1 : exact_scalar_call(sqrt, n)
        coefficient = multiply_quantum_scalars(weight, amplitude, Relations())
        return is_scalar_unit(coefficient) ? state : coefficient * state
    end
    return raising ? occupation_profile((site => 1,), 0, family) : zero_occupation_state(family)
end

function mode_ladder_action(kind::Val{:fermion}, family, raising, bindings, labels)
    site = mode_site(bindings)
    if site === nothing || (length(labels) == 1 && only(labels) isa OccupationProfile)
        profile = occupation_data(labels)
        n = mode_profile_index(profile, bindings.site)
        n !== nothing && iszero(n) != raising && return zero_occupation_state(family)
        if site !== nothing && iszero(profile.default) &&
           all(entry -> first(entry) isa Int, profile.assignments)
            odd_prefix = isodd(count(entry -> first(entry) < site, profile.assignments))
            updated = filter(entry -> first(entry) != site, profile.assignments)
            state = occupation_profile((updated..., site => (1-n)), 0, family)
            return odd_prefix ? -state : state
        end
        return sparse_occupation_action(kind, family, raising, bindings.site, profile)
    end
    n = mode_occupation(labels, site)
    iszero(n) == raising || return zero_occupation_state(family)
    parity = isodd(count(!iszero, labels[1:site-1]))
    state = mode_occupation_state(family, labels, site, 1-n)
    return parity ? -state : state
end

function mode_ladder_action(kind::Val{:boson}, family, raising, bindings, labels)
    site = mode_site(bindings)
    if site === nothing || (length(labels) == 1 && only(labels) isa OccupationProfile)
        profile = occupation_data(labels)
        n = mode_profile_index(profile, bindings.site)
        n === nothing && return sparse_occupation_action(kind, family, raising, bindings.site, profile)
        !raising && iszero(n) && return zero_occupation_state(family)
        shifted = raising ? Base.Checked.checked_add(n, one(n)) : n - one(n)
        active = filter(entry -> !is_scalar_unit(delta(first(entry), bindings.site)), profile.assignments)
        state = occupation_profile((active..., bindings.site => shifted), profile.default, family)
        amplitude = exact_scalar_call(sqrt, raising ? shifted : n)
        return isone(amplitude) ? state : amplitude * state
    end
    n = mode_occupation(labels, site)
    !raising && iszero(n) && return zero_occupation_state(family)
    shifted = raising ? Base.Checked.checked_add(n, one(n)) : n - one(n)
    amplitude = exact_scalar_call(sqrt, raising ? shifted : n)
    state = mode_occupation_state(family, labels, site, shifted)
    return isone(amplitude) ? state : amplitude * state
end

# Contract a written annihilation–creation pair on the vacuum directly,
# before the creation step constructs a one-particle occupation profile.
struct IndexedVacuumPairAction{F}
    reference::OperatorFamilyReference
    family::F
    space::AbstractSpace
end

prepare_quantum_action_rule(rule::IndexedVacuumPairAction, space) = (rule, (nothing, nothing))
quantum_rule_width(::IndexedVacuumPairAction, method) = method === (*) ? 3 : 0

function quantum_rule_candidate(value, action::IndexedVacuumPairAction, relations, cache)
    value.method === (*) && length(value.arguments) == 3 || return nothing
    lower, raise, state = value.arguments
    state.method === identity || return nothing
    left = operator_family_atom(lower, false)
    right = operator_family_atom(raise, true)
    left !== nothing && right !== nothing &&
        isequal(left.reference, action.reference) && isequal(right.reference, action.reference) ||
        return nothing
    labels = basis_ket_labels(state, action)
    labels === nothing && return nothing
    profile = occupation_data(labels)
    iszero(profile.default) && isempty(profile.assignments) || return nothing
    system = (action.space,)
    isequal(canonical_expression_systems(lower), system) &&
        isequal(canonical_expression_systems(raise), system) || return nothing
    weight = delta(only(left.indices), only(right.indices))
    result = is_additive_zero(weight) ? zero_occupation_state(action.family) :
             is_scalar_unit(weight) ? state : weight * state
    return parameterized_rule_rhs(value, result, relations)
end

struct ModeConfiguration{K}
    kind::K
    count::Union{Int,Nothing}
end

function build_modes(space, factory, captures)
    kind, count = captures.modes.kind, captures.modes.count
    family = occupation_family(space, kind, count)
    ladder_name = mode_ladder_name(kind)
    declaration = mode_declaration(kind)
    namespace = (:SymbolicQuantumTheory,)
    check = ModeSiteCheck(count)
    bounds = kind isa Val{:fermion} ? (Bounded(1),) : ()
    ladder = DeclaredOperatorFamily(namespace, declaration, ladder_name, (:site,), space, ();
                                    check_indices=check, extra_properties=bounds)
    number = DeclaredOperatorFamily(namespace, declaration, :N, (:site,), space, ();
                                    check_indices=check)
    down = ParametricBasisAction(OperatorFamilyPattern(ladder_name, (:site,), false),
        (bindings, labels...) -> mode_ladder_action(kind, family, false, bindings, labels))
    up = ParametricBasisAction(OperatorFamilyPattern(ladder_name, (:site,), true),
        (bindings, labels...) -> mode_ladder_action(kind, family, true, bindings, labels))
    occupation = ParametricBasisAction(OperatorFamilyPattern(:N, (:site,), false),
        (bindings, labels...) -> mode_number_action(family, bindings, labels))
    number_adjoint = ParametricQuantumAdjoint(OperatorFamilyPattern(:N, (:site,), false),
                                              bindings -> number(bindings.site))
    operators = NamedTuple{(ladder_name, :N)}((ladder, number))
    vacuum = occupation_profile((), 0, family)
    actions = basis_rules(space, family, (down, up, occupation))
    return QAlgebra(space; families=(; fock=family), operator_families=operators,
                    derived=(; vacuum), actions=(IndexedVacuumPairAction(ladder.reference, family, space), actions...),
                    adjoints=(number_adjoint,), commutators=mode_indexed_relations(kind, ladder), factory)
end

function checked_mode_count(count)
    count isa Integer && !(count isa Bool) && 1 <= count <= typemax(Int) ||
        throw(ArgumentError("the mode count must be a positive integer"))
    return Int(count)
end

function mode_space(name, kind, count)
    if kind isa Val{:fermion} && count !== nothing
        if count < 8sizeof(Int)-1
            return HilbertSpace(name; dimension=1 << count)
        end
        return HilbertSpace(name; properties=(FiniteDimensional(ComplexField()),))
    end
    return HilbertSpace(name)
end

function occupation_modes(name, kind, count)
    factory = QuantumDeclarationFactory(build_modes, (; modes=ModeConfiguration(kind, count)), name)
    return build_quantum_declaration(CanonicalQuantumMechanics, factory, mode_space(name, kind, count))
end

"""
    FermionModes(name::Symbol[, modes])

Declare ordered fermion modes on one system. Supply a positive site count
or a lattice to set the sites, or omit it to allow any positive integer
site. Access annihilation, creation, and number operators as `f.c[i]`,
`f.c[i]'`, and `f.N[i]`.

Specify occupations with `site => occupation` pairs, such as
`f.fock(1 => 1, 3 => 1)`. Each occupation is zero or one. Unassigned sites
have occupation `default`, which is zero when omitted. With no finite site
count, a nonzero default describes a formal background. The vacuum is
`f.vacuum` or `f.fock()`.

```julia
using Symbolics: @variables
f = FermionModes(:f, 3)
@variables i
total_number = sum(f.N[i], i)
```
"""
FermionModes(name::Symbol) = occupation_modes(name, Val(:fermion), nothing)
FermionModes(name::Symbol, count) = occupation_modes(name, Val(:fermion), checked_mode_count(count))

"""
    BosonModes(name::Symbol[, modes])

Declare boson modes on one system with nonnegative integer occupations.
Supply a positive site count or a lattice to set the sites, or omit it
to allow any positive integer site. Access annihilation, creation, and
number operators as `b.a[i]`, `b.a[i]'`, and `b.N[i]`.

Specify occupations with `site => occupation` pairs. For example,
`b.fock(2 => 3; default=1)` assigns three particles to site 2 and one to
each unassigned site. The default is zero when omitted. With no finite
site count, a nonzero default describes a formal background. The vacuum
is `b.vacuum` or `b.fock()`.

```julia
using Symbolics: @variables
b = BosonModes(:b)
@variables i
total_number = sum(b.N[i], i)  # Formal sum over the unspecified site set
```
"""
BosonModes(name::Symbol) = occupation_modes(name, Val(:boson), nothing)
BosonModes(name::Symbol, count) = occupation_modes(name, Val(:boson), checked_mode_count(count))

FermionModes(name::Symbol, lattice::Lattice) = FermionModes(name, length(lattice))
BosonModes(name::Symbol, lattice::Lattice) = BosonModes(name, length(lattice))

function declared_mode_ladder(expr)
    label = operator_family_atom(expr, false)
    label === nothing && return false
    reference = label.reference
    return reference.namespace === (:SymbolicQuantumTheory,) &&
           ((reference.declaration === :FermionModes && reference.name === :c) ||
            (reference.declaration === :BosonModes && reference.name === :a))
end
