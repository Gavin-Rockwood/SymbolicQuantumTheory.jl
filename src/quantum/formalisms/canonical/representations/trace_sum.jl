struct AbstractTraceBasis
    boundary::CanonicalBoundary
end

Base.isequal(left::AbstractTraceBasis, right::AbstractTraceBasis) = isequal(left.boundary, right.boundary)
Base.hash(basis::AbstractTraceBasis, seed::UInt) =
    hash(basis.boundary.pairing, hash(basis.boundary.space, seed))
distinct_sum_axis(::AbstractTraceBasis) = true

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

trace_basis_domain(domain) = domain
trace_basis_domain(domain::Tuple) = unique_declarations(domain)

(axis::TraceBasisAxis)(indices...) = trace_basis_domain(axis.domain(indices[axis.offset+1:end]...))

struct TraceSummand{B<:Tuple,S<:Tuple,F} <: Function
    operator::CanonicalExpr
    bases::B
    slots::S
    established::Bool
    body::F
end

const HeldTrace = BoundQuantumSum{<:TraceSummand}
trace_operator(held::HeldTrace) = held.summand.operator

trace_summand(A, state) = state' * A * state

function (summand::TraceSummand)(indices...)
    summand.body === nothing || return summand.body(indices...)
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

function check_trace_basis_dimension(boundary, count, relations)
    dimension = trace_space_dimension(boundary.space, boundary.pairing.field, relations)
    dimension === nothing || count == dimension ||
        throw(ArgumentError("the declared basis size is incompatible with the Hilbert space dimension"))
    return nothing
end

function select_trace_sum_basis(boundary, scope, operator, relations)
    candidates = trace_families(boundary, scope)
    isempty(candidates) && return AbstractTraceBasis(boundary)
    rightmost = rightmost_trace_word(operator, boundary.space)
    selected = first(sort!(candidates; by=basis -> trace_basis_priority(basis, operator, rightmost), rev=true))
    sizes = finite_family_domain_sizes(selected.family)
    if sizes !== nothing && all(!isnothing, sizes)
        check_trace_basis_dimension(boundary, prod(big, sizes), relations)
    end
    return selected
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

function trace_sum_on_bases(A, bases, established)
    names = Symbol[]
    domains = Any[]
    slots = map(bases) do basis
        axes = trace_sum_axes(basis)
        offset = length(names)
        for (name, domain) in pairs(axes)
            push!(names, trace_sum_index_name(name, names))
            push!(domains, domain isa Function ? TraceBasisAxis(domain, offset) : trace_basis_domain(domain))
        end
        return offset+1:length(names)
    end
    return sum(TraceSummand(A, bases, slots, established, nothing), Tuple(names), Tuple(domains))
end

function validate_sum_expansion(summand::TraceSummand, labels, relations)
    isempty(labels) && length(summand.bases) > 1 && return nothing
    for (basis, slots) in zip(summand.bases, summand.slots)
        basis isa BoundQuantumFamily || continue
        count = length(Set(label[slots] for label in labels))
        check_trace_basis_dimension(family_boundary(basis.family), count, relations)
    end
    return nothing
end

function held_trace(A, boundaries, established, relations)
    operator = trace_scoped_operand(A, relations)
    bases = map(boundary -> select_trace_sum_basis(boundary, A.algebra, operator, relations), boundaries)
    return trace_sum_on_bases(A, bases, established)
end

function rebuild_trace_sum(held, established, body)
    summand = held.summand
    trace = TraceSummand(summand.operator, summand.bases, summand.slots, established, body)
    return BoundQuantumSum(trace, held.names, held.domains, held.indices)
end

function sum_body_simplify(::HeldTrace, body, relations)
    value = sum_body_simplify(body, relations)
    if value isa Point && value.method === evaluate &&
       first(value.arguments).method === inner_product
        # Keep the Dirac expression when interpretation only rebuilt an opaque overlap.
        return body
    end
    return value
end

# An alpha-renaming or a different basis choice retains the same trace.
Base.isequal(left::HeldTrace, right::HeldTrace) =
    isequal(trace_operand_identity(trace_operator(left)), trace_operand_identity(trace_operator(right)))
Base.:(==)(left::HeldTrace, right::HeldTrace) = isequal(left, right)
Base.hash(held::HeldTrace, seed::UInt) = hash(trace_operand_identity(trace_operator(held)), hash(HeldTrace, seed))

own_domain_requirements(held::HeldTrace) =
    held.summand.established ? () : (trace_existence(trace_operator(held)),)
expression_operands(held::HeldTrace) = (trace_operator(held),)

trace_scalar(value) = value
trace_scalar(held::HeldTrace) = Point(sum, (held,), ComplexField(), ())
is_trace_scalar(value) = value isa Point && value.method === sum && value.arguments isa Tuple{HeldTrace}
unwrap_trace_scalar(value) = is_trace_scalar(value) ? only(value.arguments) : value
QExpr{CanonicalQuantumMechanics}(held::HeldTrace) = QExpr{CanonicalQuantumMechanics}(trace_scalar(held))

belongs(held::HeldTrace, space::AbstractSpace) = belongs(trace_scalar(held), space)
comparable(::HeldTrace, ::HeldTrace) = true
comparable(held::HeldTrace, value::Union{Number,CanonicalExpr}) = comparable(trace_scalar(held), value)
comparable(value::Union{Number,CanonicalExpr}, held::HeldTrace) = comparable(value, trace_scalar(held))
comparable(held::HeldTrace, value::Point) = comparable(trace_scalar(held), value)
comparable(value::Point, held::HeldTrace) = comparable(value, trace_scalar(held))

for op in (:+, :-, :*)
    @eval begin
        Base.$op(left::HeldTrace, right::HeldTrace) = $op(trace_scalar(left), trace_scalar(right))
        Base.$op(left::HeldTrace, right::Union{Number,Point,CanonicalExpr}) = $op(trace_scalar(left), right)
        Base.$op(left::Union{Number,Point,CanonicalExpr}, right::HeldTrace) = $op(left, trace_scalar(right))
    end
end

Base.:-(held::HeldTrace) = -trace_scalar(held)
Base.:*(held::HeldTrace, value::CanonicalExpr) = trace_scalar(held) * value
Base.:*(value::ScalarQuotient, held::HeldTrace) = value * trace_scalar(held)
Base.conj(held::HeldTrace) = conj(trace_scalar(held))
Base.adjoint(held::HeldTrace) = conj(held)

function rebuild_trace_operator(held, A, relations)
    result = tr(A; relations)
    if result isa HeldTrace && length(held.names) == length(result.names)
        return BoundQuantumSum(result.summand, held.names, result.domains, result.indices)
    end
    return result
end

rebuild_expression(held::HeldTrace, arguments::Tuple, relations::Relations) =
    rebuild_trace_operator(held, only(arguments), relations)
rebuild_constructed(::typeof(sum), value::Point, arguments::Tuple, relations) = trace_scalar(only(arguments))
construct_core_term(::typeof(sum), arguments::Tuple{HeldTrace}) = trace_scalar(only(arguments))

function map_sum_scalars(f, held::HeldTrace, scope)
    A = map_sum_scalars(f, trace_operator(held), scope)
    return A === trace_operator(held) ? held : rebuild_trace_operator(held, A, Relations())
end

substitute_sum(held::HeldTrace, replacements) = substitute_sum_scalars(held, replacements)

show_constructed(io::IO, ::typeof(sum), value::Point) = show(io, only(value.arguments))
