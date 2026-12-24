struct OccupationSector
    parent::QAlgebra{CanonicalQuantumMechanics}
    totals::UnitRange{Int}
end

function sector_occupation_family(algebra::QAlgebra{CanonicalQuantumMechanics})
    family = occupation_mode_family(algebra)
    family !== nothing ||
        throw(ArgumentError("a sector requires a boson, fermion, or multiparticle mode algebra"))
    return family
end

function checked_sector_total(total::Integer)
    !(total isa Bool) && total >= 0 ||
        throw(ArgumentError("a sector requires nonnegative integer totals"))
    total <= typemax(Int) || throw(OverflowError("the particle total exceeds Int"))
    return Int(total)
end

"""
    sector(model, n)
    sector(model, totals)

Select occupation states of a mode algebra with total particle number
`n` or in the nonempty unit range `totals`. A finite cap can make a sector
empty. With an unspecified or symbolic number of sites only the vacuum
can be enumerated, except when the cap is zero and all nonzero totals
are impossible.

Use `length(selection)` to count states, `occupation_labels(selection)` to
enumerate them, and `operator_matrix(A, target, source)` for a rectangular
matrix block. Matrix selection applies at the endpoints of the entire
operator expression.
"""
sector(algebra::QAlgebra{CanonicalQuantumMechanics}, total::Integer) =
    sector(algebra, total:total)

function sector(algebra::QAlgebra{CanonicalQuantumMechanics}, totals::AbstractRange{<:Integer})
    sector_occupation_family(algebra)
    !isempty(totals) && isone(step(totals)) ||
        throw(ArgumentError("a sector needs a nonempty ascending unit range"))
    lower = checked_sector_total(first(totals))
    upper = checked_sector_total(last(totals))
    return OccupationSector(algebra, lower:upper)
end

sector(algebra::QAlgebra{CanonicalQuantumMechanics}, totals) =
    throw(ArgumentError("select an integer total or an ascending integer unit range"))

function Base.show(io::IO, selection::OccupationSector)
    name = quantum_algebra_space_name(selection.parent)
    lower, upper = first(selection.totals), last(selection.totals)
    print(io, "sector(", name, ", ", lower)
    lower == upper || print(io, ':', upper)
    return print(io, ')')
end

Base.show(io::IO, ::MIME"text/plain", selection::OccupationSector) = show(io, selection)

# Truncate impossible totals without assuming a site count for a formal model.
function occupation_sector_axes(selection::OccupationSector)
    check = sector_occupation_family(selection.parent).check_labels
    lower, upper = first(selection.totals), last(selection.totals)
    sites, cap = check.count, check.cap
    if cap === 0
        upper = 0
    elseif sites isa Int
        cap === nothing || (upper = Int(min(upper, widen(sites) * cap)))
    elseif upper != 0
        throw(ArgumentError("a nonvacuum sector requires a concrete finite number of sites"))
    end
    return sites, cap, lower:upper
end

# Stop as soon as an individual count proves that a machine-sized length
# is impossible. The recurrence needs at most the smaller binomial index.
function checked_sector_binomial(n, k)
    k = min(k, n - k)
    count = big(1)
    for j in 1:k
        count = div(count * (n - j + 1), j)
        count <= typemax(Int) || throw(OverflowError("the occupation sector length exceeds Int"))
    end
    return count
end

# Count all weak compositions with sum at most total. The offset for a
# cap violation is cap+1 in each included subset (inclusion–exclusion).
function occupation_prefix_count(sites, total, cap)
    total < 0 && return big(0)
    if cap === nothing || total <= cap
        return binomial(big(total) + sites, Int(min(total, sites)))
    end
    stride = widen(cap) + 1
    count = big(0)
    for violations in 0:Int(min(sites, div(total, stride)))
        remainder = total - violations * stride
        ways = binomial(big(sites), violations) *
               binomial(big(remainder) + sites, Int(min(remainder, sites)))
        count += isodd(violations) ? -ways : ways
    end
    return count
end

function Base.length(selection::OccupationSector)
    sites, cap, totals = occupation_sector_axes(selection)
    isempty(totals) && return 0
    cap === 0 && return 1
    sites isa Int || return 1
    lower, upper = widen(first(totals)), widen(last(totals))
    if cap === nothing
        checked_sector_binomial(upper + sites - 1, sites - 1)
    else
        maximum_total = widen(sites) * cap
        # Reflect under n_i ↦ cap-n_i to keep intervals near the high
        # boundary as cheap to count as their counterparts near zero.
        if lower + upper > maximum_total
            lower, upper = maximum_total - upper, maximum_total - lower
        end
        central = clamp(div(maximum_total, 2), lower, upper)
        # Each disjoint pair with total between 1 and 2cap-1 admits at
        # least two assignments. Such pair totals can fit simultaneously
        # when there are at least this many particles and vacancies.
        pairs = min(div(sites, 2), central, maximum_total - central)
        pairs < 8sizeof(Int) - 1 || throw(OverflowError("the occupation sector length exceeds Int"))
    end
    count = occupation_prefix_count(sites, upper, cap) -
            occupation_prefix_count(sites, lower - 1, cap)
    count <= typemax(Int) || throw(OverflowError("the occupation sector length exceeds Int"))
    return Int(count)
end

# Fill the largest label for a given total, or the largest suffix for a
# fixed prefix. The caller has already checked that the total is feasible.
function fill_occupation_suffix!(label, start, total, cap)
    for site in start:length(label)
        n = min(total, cap)
        label[site] = n
        total -= n
    end
    return label
end

function next_occupation_label!(label, cap)
    suffix = label[end]
    for site in (length(label) - 1):-1:1
        if label[site] > 0 && suffix < widen(cap) * (length(label) - site)
            label[site] -= 1
            fill_occupation_suffix!(label, site + 1, suffix + 1, cap)
            return true
        end
        suffix += label[site]
    end
    return false
end

"""
    occupation_labels(selection)

Return occupation tuples in ascending total-particle order and decreasing
lexicographic order within each total. A vacuum on a formal site domain
is written as the empty tuple.
"""
function occupation_labels(selection::OccupationSector)
    count = length(selection)
    labels = Vector{Tuple}(undef, count)
    iszero(count) && return labels
    sites, cap, totals = occupation_sector_axes(selection)
    sites isa Int || return Tuple[()]
    label = zeros(Int, sites)
    position = 1
    for total in totals
        ceiling = cap === nothing ? total : cap
        fill_occupation_suffix!(label, 1, total, ceiling)
        while true
            labels[position] = Tuple(label)
            next_occupation_label!(label, ceiling) || break
            position += 1
        end
        position += 1
    end
    return labels
end

function prepare_matrix_states(selection::OccupationSector, order=nothing)
    order === nothing || throw(ArgumentError("a sector already supplies its ordered occupation labels"))
    basis = selection.parent.fock
    family = matrix_family(basis)
    labels = occupation_labels(selection)
    states = map(labels) do label
        return isempty(label) ? selection.parent.vacuum : matrix_basis_state(basis, label)
    end
    return (; states, boundaries=(family_boundary(family),))
end

matrix_selection_scope(selection::OccupationSector) = selection.parent

sector_zero_block(A, target, source, relations) = false

function sector_zero_block(A, target::OccupationSector, source::OccupationSector, relations)
    target.parent === source.parent && quantum_algebra_for(A, target.parent.space) === target.parent ||
        return false
    isempty(relations.equations) && isempty(relations.rules) || return false
    change = particle_change(A)
    change === nothing && return false
    first_target, last_target = first(target.totals), last(target.totals)
    first_source, last_source = first(source.totals), last(source.totals)
    disjoint = big(last_source) + change < first_target || big(first_source) + change > last_target
    return disjoint && full_quantum_operator_domain(A) &&
           indexed_relation_domain(A, relations; formal=true)
end
