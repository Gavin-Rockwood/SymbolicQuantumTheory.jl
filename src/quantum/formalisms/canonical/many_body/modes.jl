const ModeCount = Union{Nothing,Int,Symbolics.Num}

struct ModeSiteCheck
    count::ModeCount
end

function mode_site_domain(check::ModeSiteCheck)
    count = check.count
    count === nothing && return UnspecifiedModeSites()
    count isa Int && return Base.OneTo(count)
    return SymbolicModeSites(count)
end

operator_index_domains(check::ModeSiteCheck) = (mode_site_domain(check),)

function (check::ModeSiteCheck)(indices)
    length(indices) == 1 || throw(ArgumentError("a mode operator takes one site index"))
    label = only(indices)
    index = scalar_raw(label)
    check.count isa Symbolics.Num && validate_operator_index(label, FamilyRange(1, 1, check.count))
    if label isa Symbolics.Num && index isa SymbolicUtils.BasicSymbolic
        belongs(label, RealField()) || throw(ArgumentError("a symbolic mode site must be real"))
        return indices
    end
    index isa Integer && !(index isa Bool) ||
        throw(ArgumentError("a mode site must be an integer or a symbolic site"))
    upper = check.count isa Int ? check.count : typemax(Int)
    1 <= index <= upper || throw(ArgumentError("mode site $index is out of range"))
    return (Int(index),)
end

struct OccupationCheck
    count::ModeCount
    cap::Union{Nothing,Int}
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
    n isa Integer && !(n isa Bool) && n >= 0 && (check.cap === nothing || n <= check.cap)

function check_occupation(check, n)
    valid_occupation(check, n) || throw(ArgumentError(check.cap === nothing ?
        "occupations must be nonnegative integers" :
        "occupations must be integers between zero and $(check.cap)"))
    check_defining_data(n)
    return n
end

function (check::OccupationCheck)(labels...)
    !(check.count isa Int) || length(labels) == check.count ||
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
    check.count isa Int && return labels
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
    if check.count isa Int && all(entry -> first(entry) isa Int, active)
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

struct ModeConfiguration{A}
    declaration::Symbol
    ladder::Symbol
    angle::A
    cap::Union{Nothing,Int}
    count::ModeCount
end

function occupation_family(space, configuration::ModeConfiguration)
    count, cap = configuration.count, configuration.cap
    axis = cap === nothing ? (:value, (:integers, true)) :
           (:value, (:range, 0, 1, cap, false, false))
    schema = if count isa Int
        ntuple(_ -> axis, count)
    elseif count === nothing
        ((:occupation, :finite_support),)
    else
        ((:occupation, basis_domain_key(FamilyRange(1, 1, count))),)
    end
    reference = BasisFamilyReference((:SymbolicQuantumTheory,), configuration.declaration, :fock, schema)
    return DeclaredBasisFamily(OccupationCheck(count, cap), reference, space)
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

function mode_top_action(family, bindings, labels)
    n = mode_profile_index(occupation_data(labels), bindings.site)
    n === nothing && return nothing
    return n == family.check_labels.cap ? family(labels...) : zero_occupation_state(family)
end

# A single occupied site only contributes when a lowering operator selects
# that site. In this case it has no occupied predecessors.
function singleton_mode_lowering(family, site, profile)
    length(profile.assignments) == 1 && iszero(profile.default) || return nothing
    index, n = only(profile.assignments)
    weight = delta(site, index)
    is_additive_zero(weight) && return zero_occupation_state(family)
    state = occupation_profile((index => (n - one(n)),), 0, family)
    amplitude = exact_scalar_call(sqrt, n)
    coefficient = multiply_quantum_scalars(weight, amplitude, Relations())
    return is_scalar_unit(coefficient) ? state : coefficient * state
end

# Use a wider integer when accumulating a prefix, including a default
# background that can fill many sites without materializing any of them.
wide_occupation(n::Integer) = Int128(n)
wide_occupation(n::Union{Int128,UInt128}) = big(n)

function mode_prefix(profile::OccupationProfile, site)
    default = wide_occupation(profile.default)
    literal = scalar_raw(site)
    if !iszero(default) && !(literal isa Integer)
        return nothing
    end
    prefix = iszero(default) ? default : (wide_occupation(literal) - 1) * default
    for (position, occupation) in profile.assignments
        is_scalar_unit(delta(position, site)) && continue
        # Concrete site indices fit in Int. Widen before subtracting.
        left = scalar_raw(position)
        difference = left isa Integer && literal isa Integer ?
                     wide_occupation(left) - wide_occupation(literal) :
                     scalar_raw(position - site)
        difference isa Real && isfinite(difference) || return nothing
        difference < 0 && (prefix += wide_occupation(occupation) - default)
    end
    return prefix
end

function mode_ladder_weight(angle, raising, n, prefix)
    phase = mode_phase(angle, raising ? prefix : -prefix)
    amplitude = exact_scalar_call(sqrt, n)
    return multiply_quantum_scalars(phase, amplitude, Relations())
end

function mode_ladder_action(angle, family, raising, bindings, labels)
    cap = family.check_labels.cap
    cap == 0 && return zero_occupation_state(family)
    site = mode_site(bindings)
    site_label = bindings.site
    profile = site === nothing || (length(labels) == 1 && only(labels) isa OccupationProfile) ?
              occupation_data(labels) : nothing
    n = profile === nothing ? mode_occupation(labels, site) : mode_profile_index(profile, site_label)
    if n === nothing
        return raising ? nothing : singleton_mode_lowering(family, site_label, profile)
    end
    (raising ? n == cap : iszero(n)) && return zero_occupation_state(family)
    shifted = raising ? Base.Checked.checked_add(n, one(n)) : n - one(n)

    prefix = if iszero_mode_angle(angle)
        0
    elseif profile === nothing
        sum(i -> wide_occupation(labels[i]), 1:min(site - 1, length(labels)); init=Int128(0))
    else
        mode_prefix(profile, site_label)
    end
    prefix === nothing && return nothing
    if profile === nothing
        state = mode_occupation_state(family, labels, site, shifted)
    else
        active = filter(entry -> !is_scalar_unit(delta(first(entry), site_label)), profile.assignments)
        state = occupation_profile((active..., site_label => shifted), profile.default, family)
    end
    weight = mode_ladder_weight(angle, raising, raising ? shifted : n, prefix)
    is_scalar_unit(weight) && return state
    isequal(weight, -1) && return -state
    return weight * state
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

function build_modes(space, factory, captures)
    configuration = captures.modes
    (; declaration, angle, cap, count) = configuration
    ladder_name = configuration.ladder
    family = occupation_family(space, configuration)
    namespace = (:SymbolicQuantumTheory,)
    check = ModeSiteCheck(count)
    bounds = cap === nothing ? () : (Bounded(cap),)
    ladder = DeclaredOperatorFamily(namespace, declaration, ladder_name, (:site,), space, ();
                                    check_indices=check, extra_properties=bounds)
    number = DeclaredOperatorFamily(namespace, declaration, :N, (:site,), space, ();
                                    check_indices=check)
    down = ParametricBasisAction(OperatorFamilyPattern(ladder_name, (:site,), false),
        (bindings, labels...) -> mode_ladder_action(angle, family, false, bindings, labels))
    up = ParametricBasisAction(OperatorFamilyPattern(ladder_name, (:site,), true),
        (bindings, labels...) -> mode_ladder_action(angle, family, true, bindings, labels))
    occupation = ParametricBasisAction(OperatorFamilyPattern(:N, (:site,), false),
        (bindings, labels...) -> mode_number_action(family, bindings, labels))
    number_adjoint = ParametricQuantumAdjoint(OperatorFamilyPattern(:N, (:site,), false),
                                              bindings -> number(bindings.site))
    operators = NamedTuple{(ladder_name, :N)}((ladder, number))
    local_actions = (down, up, occupation)
    top = if cap === nothing
        nothing
    else
        projector = DeclaredOperatorFamily(namespace, declaration, :Pmax, (:site,), space,
                                           (:hermitian,); check_indices=check)
        operators = merge(operators, (; Pmax=projector))
        project = ParametricBasisAction(OperatorFamilyPattern(:Pmax, (:site,), false),
            (bindings, labels...) -> mode_top_action(family, bindings, labels))
        local_actions = (local_actions..., project)
        projector
    end
    vacuum = occupation_profile((), 0, family)
    actions = basis_rules(space, family, local_actions)
    if cap != 0
        actions = (IndexedVacuumPairAction(ladder.reference, family, space), actions...)
    end
    return QAlgebra(space; families=(; fock=family), operator_families=operators,
                    derived=(; vacuum), actions, adjoints=(number_adjoint,),
                    commutators=mode_indexed_relations(angle, cap, ladder, top), factory)
end

function checked_mode_count(count)
    literal = scalar_raw(count)
    if count isa Symbolics.Num && literal isa SymbolicUtils.BasicSymbolic && belongs(count, RealField())
        return count
    end
    literal isa Integer && !(literal isa Bool) && 1 <= literal <= typemax(Int) ||
        throw(ArgumentError("the mode count must be a positive integer or a formal real upper bound"))
    return Int(literal)
end

function mode_space(name, cap, count)
    cap == 0 && return HilbertSpace(name; dimension=1)
    if cap !== nothing && count isa Int
        side = widen(cap) + 1
        dimension = 1
        for _ in 1:count
            dimension <= typemax(Int) ÷ side ||
                return HilbertSpace(name; properties=(FiniteDimensional(ComplexField()),))
            dimension *= Int(side)
        end
        return HilbertSpace(name; dimension)
    end
    return HilbertSpace(name)
end

function occupation_modes(name, declaration, ladder, angle, cap, count)
    configuration = ModeConfiguration(declaration, ladder, angle, cap, count)
    factory = QuantumDeclarationFactory(build_modes, (; modes=configuration), name)
    return build_quantum_declaration(CanonicalQuantumMechanics, factory, mode_space(name, cap, count))
end

function checked_mode_cap(cap)
    cap === nothing && return nothing
    literal = scalar_raw(cap)
    literal isa Integer && !(literal isa Bool) && 0 <= literal <= typemax(Int) ||
        throw(ArgumentError("max_occupation must be a nonnegative integer or nothing"))
    return Int(literal)
end

"""
    multiparticle(θ[, L]; max_occupation=nothing, name=:multiparticle)

Declare ordered occupation modes on one Hilbert space. The real exchange
angle `θ` multiplies a lowering action by `exp(-im * θ * prefix)`, where
`prefix` is the total occupation of sites before the acted-on site. Raising
uses the conjugate phase.

Use `system.a[i]`, `system.a[i]'`, `system.N[i]`, and
`system.fock(site => occupation, ...)`. A finite `max_occupation` is an
inclusive per-site cap and adds the projector `system.Pmax[i]`. Omitting it
allows every nonnegative occupation independently of the angle. Omit `L`
for unspecified sites or supply a positive integer or symbolic upper bound.
"""
function multiparticle(angle, count=nothing; max_occupation=nothing, name::Symbol=:multiparticle)
    sites = count === nothing ? nothing : checked_mode_count(count)
    return occupation_modes(name, :MultiparticleModes, :a, checked_mode_angle(angle),
                            checked_mode_cap(max_occupation), sites)
end

"""
    FermionModes(name::Symbol[, modes])

Declare ordered fermion modes on one system. Supply a positive integer
site count or a lattice to set the sites. A symbolic upper bound keeps
the one-based site range formal. Omit the count to allow any positive
integer site. Access annihilation, creation, and number operators as
`f.c[i]`, `f.c[i]'`, and `f.N[i]`.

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
FermionModes(name::Symbol) = occupation_modes(name, :FermionModes, :c, π, 1, nothing)
FermionModes(name::Symbol, count) = occupation_modes(name, :FermionModes, :c, π, 1, checked_mode_count(count))

"""
    BosonModes(name::Symbol[, modes])

Declare boson modes on one system with nonnegative integer occupations.
Supply a positive integer site count or a lattice to set the sites. A
symbolic upper bound keeps the one-based site range formal. Omit the count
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
BosonModes(name::Symbol) = occupation_modes(name, :BosonModes, :a, 0, nothing, nothing)
BosonModes(name::Symbol, count) = occupation_modes(name, :BosonModes, :a, 0, nothing, checked_mode_count(count))

FermionModes(name::Symbol, lattice::Lattice) = FermionModes(name, length(lattice))
BosonModes(name::Symbol, lattice::Lattice) = BosonModes(name, length(lattice))

function declared_mode_ladder(expr)
    label = operator_family_atom(expr, false)
    label === nothing && return false
    reference = label.reference
    return reference.namespace === (:SymbolicQuantumTheory,) &&
           ((reference.declaration === :FermionModes && reference.name === :c) ||
            (reference.declaration in (:BosonModes, :MultiparticleModes) && reference.name === :a))
end
