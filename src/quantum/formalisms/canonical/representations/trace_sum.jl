struct AbstractTraceBasis
    boundary::CanonicalBoundary
end

function (basis::AbstractTraceBasis)(index)
    check_ket_indices((index,))
    boundary = basis.boundary
    vector = Point(basis_vector, (boundary.space, index, boundary.pairing), boundary.space, ())
    return ket(vector; pairing=boundary.pairing)
end

function Base.show(io::IO, basis::AbstractTraceBasis)
    print(io, "I[", display_space_label(basis.boundary.space), ']')
end

function show_sum_domain(io, basis::AbstractTraceBasis, name)
    print(io, raw"\mathcal{I}_{")
    show_latex_system(io, basis.boundary.space)
    print(io, '}')
end

# A family's dependent domain sees only the preceding indices from that family.
struct TraceBasisAxis{F} <: Function
    domain::F
    offset::Int
end

(axis::TraceBasisAxis)(indices...) = axis.domain(indices[axis.offset+1:end]...)

struct TraceSummand{B<:Tuple,S<:Tuple} <: Function
    operator::CanonicalExpr
    bases::B
    slots::S
end

trace_summand(A, state) = state' * A * state

function (summand::TraceSummand)(indices...)
    states = map(summand.bases, summand.slots) do basis, slots
        basis(indices[slots]...)
    end
    return trace_summand(summand.operator, foldl(*, states))
end

function rightmost_trace_word(A, system)
    system in canonical_expression_systems(A) || return nothing
    if A.method === (*)
        for factor in Iterators.reverse(A.arguments)
            word = rightmost_trace_word(factor, system)
            word === nothing || return word
        end
    end
    return A
end

function trace_basis_priority(basis, operator, rightmost)
    immediate_eigen, immediate_action, eigen, actions = 0, 0, 0, 0
    for rule in prepared_quantum_rules(basis.algebra).actions
        rule isa BasisActionRule && rule.operator !== nothing && rule.family isa DeclaredBasisFamily &&
            isequal(rule.family.reference, basis.family.reference) &&
            contains_trace_action(operator, rule.operator) || continue
        immediate = isequal(rightmost, rule.operator)
        immediate_eigen += immediate && rule.eigen
        immediate_action += immediate
        eigen += rule.eigen
        actions += 1
    end
    return (immediate_eigen, immediate_action, eigen, actions)
end

function select_trace_sum_basis(boundary, scope, operator)
    candidates = trace_families(boundary, scope)
    isempty(candidates) && return AbstractTraceBasis(boundary)
    rightmost = rightmost_trace_word(operator, boundary.space)
    return first(sort!(candidates; by=basis -> trace_basis_priority(basis, operator, rightmost), rev=true))
end

trace_sum_axes(basis::AbstractTraceBasis) = (i=basis,)
trace_sum_axes(basis::BoundQuantumFamily) = basis.family.index_domains

function trace_sum_index_name(name, used)
    candidate, suffix = name, 2
    while candidate in used
        candidate = Symbol(name, '_', suffix)
        suffix += 1
    end
    return candidate
end

function trace_sum_on_bases(A, bases)
    names = Symbol[]
    domains = Any[]
    slots = map(bases) do basis
        axes = trace_sum_axes(basis)
        offset = length(names)
        for (name, domain) in pairs(axes)
            push!(names, trace_sum_index_name(name, names))
            push!(domains, domain isa Function && offset > 0 ? TraceBasisAxis(domain, offset) : domain)
        end
        return offset+1:length(names)
    end
    return sum(TraceSummand(A, bases, slots), Tuple(names), Tuple(domains))
end

"""
    trace_sum(A; relations=Relations())

Hold the diagonal sum of a canonical endomorphism over complete orthonormal
bases of its exposed systems. Use a declared basis when available, preferring
one with applicable action rules. Otherwise keep an abstract orthonormal basis
and its index set. Forming the sum requires neither enumeration nor convergence.
"""
function trace_sum(A::CanonicalExpr; relations::Relations=Relations())
    relations = quantum_rewrite_relations(A, relations)
    boundaries = validate_quantum_trace(A, relations)
    operator = trace_scoped_operand(A, relations)
    bases = map(boundary -> select_trace_sum_basis(boundary, A.algebra, operator), boundaries)
    return trace_sum_on_bases(A, bases)
end
