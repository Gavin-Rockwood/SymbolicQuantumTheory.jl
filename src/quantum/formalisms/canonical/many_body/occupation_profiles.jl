function Base.show(io::IO, profile::OccupationProfile)
    for (index, (site, occupation)) in enumerate(profile.assignments)
        index == 1 || print(io, ", ")
        print(io, site, " => ", occupation)
    end
    isempty(profile.assignments) || print(io, "; ")
    print(io, "default = ", profile.default)
end

function show_latex_atom(io::IO, profile::OccupationProfile)
    for (index, (site, occupation)) in enumerate(profile.assignments)
        index == 1 || print(io, raw",\;")
        show_latex_atom(io, latex_family_index(site))
        print(io, raw"\mapsto ")
        show_latex_atom(io, occupation)
    end
    isempty(profile.assignments) || print(io, raw";\;")
    print(io, raw"\mathrm{default}=")
    return show_latex_atom(io, profile.default)
end

latex_label(profile::OccupationProfile) = sprint(show_latex_atom, profile)

function is_mode_operator_label(label::OperatorFamilyLabel)
    reference = label.reference
    return reference.namespace === (:SymbolicQuantumTheory,) && reference.arity == 1 &&
           ((reference.declaration === :FermionModes && reference.name in (:c, :N, :Pmax)) ||
            (reference.declaration in (:BosonModes, :MultiparticleModes) && reference.name in (:a, :N, :Pmax)))
end

function show_latex_mode_operator(io, label, system=nothing)
    print(io, latex_operator_label(operator_family_name(label)), "_{")
    show_latex_atom(io, latex_family_index(only(operator_family_indices(label))))
    if system !== nothing
        print(io, ',')
        show_latex_system(io, system)
    end
    return print(io, '}')
end

function collect_free_indices!(indices, profile::OccupationProfile, from_index=false)
    for (site, _) in profile.assignments
        collect_free_indices!(indices, site, true)
    end
    return indices
end

function map_sum_scalars(f, profile::OccupationProfile, scope)
    assignments = map(profile.assignments) do (site, occupation)
        return map_sum_scalars(f, site, scope) => occupation
    end
    return assignments === profile.assignments ? profile : OccupationProfile(profile.default, assignments)
end

function rebuild_occupation_profile(family, indices)
    profile = only(indices)
    result = occupation_profile(profile.assignments, profile.default, family)
    return result.method === identity ? only(result.arguments) : result
end

rebuild_sum_basis_leaf(::CanonicalAtom, family, indices::Tuple{OccupationProfile}, arguments) =
    rebuild_occupation_profile(family, indices)

rebuild_sum_basis_leaf(::Map, family, indices::Tuple{OccupationProfile}, arguments) =
    rebuild_occupation_profile(family, indices)
