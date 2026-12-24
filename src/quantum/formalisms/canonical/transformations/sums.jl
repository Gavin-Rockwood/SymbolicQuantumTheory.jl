import Base: sum

struct BoundQuantumSum{F}
    summand::F
    names::Tuple{Vararg{Symbol}}
    domains::Tuple
    indices::Tuple{Vararg{Symbolics.Num}}
end

struct ExpressionSumSummand{E,I} <: Function
    expression::E
    indices::I
end

(summand::ExpressionSumSummand)(labels...) =
    substitute_sum_scalars(summand.expression, Dict(zip(summand.indices, labels)))

struct SubstitutedSumSummand{F,R} <: Function
    source::F
    replacements::R
end

(summand::SubstitutedSumSummand)(labels...) =
    substitute_sum_call(summand.source, labels, summand.replacements, substitute_sum_scalars)

struct SubstitutedSumVector{D,R}
    source::D
    replacements::R
end

"""
    sum(expr, index::Symbolics.Num, domain)
    sum(expr, indices::Tuple{Vararg{Symbolics.Num}}, domains::Tuple)
    sum(f, name::Symbol, domain)
    sum(f, names::Tuple{Vararg{Symbol}}, domains::Tuple)

Hold a sum without iterating its domains. Bind symbolic variables in an
existing expression or use a `do` block to define the summand. Each dependent
domain is a function of the preceding indices in their written order.

```julia
@variables j m
sum(j^2 + m^2, (j, m), (0:2, j -> -j:j))
```

Call `expand` to materialize a finite sum. Infinite or unknown domains stay
formal.
"""
sum(f::Function, name::Symbol, domain) = sum(f, (name,), (domain,))

function sum(f::Function, names::Tuple{Vararg{Symbol}}, domains::Tuple)
    !isempty(names) && length(names) == length(domains) ||
        throw(ArgumentError("a bound sum needs one named index per domain"))
    allunique(names) || throw(ArgumentError("bound index names must be distinct"))
    indices = map(name -> Symbolics.variable(gensym(name)), names)
    return BoundQuantumSum(f, names, domains, indices)
end

sum(expr::Union{CanonicalExpr,ScalarValue}, index::Symbolics.Num, domain) =
    sum(expr, (index,), (domain,))

function sum(expr::Union{CanonicalExpr,ScalarValue}, indices::Tuple{Vararg{Symbolics.Num}}, domains::Tuple)
    all(index -> SymbolicUtils.issym(Symbolics.value(index)), indices) ||
        throw(ArgumentError("sum indices must be atomic symbolic variables"))
    names = map(index -> Symbolics.getname(Symbolics.value(index)), indices)
    return sum(ExpressionSumSummand(expr, indices), names, domains)
end

sum_finite_axis(domain) = nothing
sum_finite_axis(domain::Tuple) = domain
sum_finite_axis(domain::AbstractVector) =
    Base.IteratorSize(typeof(domain)) isa Union{Base.HasLength,Base.HasShape} ? domain : nothing

function sum_finite_axis(domain::SubstitutedSumVector)
    source = sum_finite_axis(domain.source)
    source === nothing && return nothing
    return Iterators.map(label -> substitute_sum_scalars(label, domain.replacements), source)
end

function sum_finite_axis(domain::FamilyRange)
    size = basis_domain_size(domain)
    size === nothing && return nothing
    iszero(size) && return ()
    lower, step, upper = map(Symbolics.value, (domain.lower, domain.step, domain.upper))
    return lower:step:upper
end

empty_sum_axis(domain) = false
empty_sum_axis(domain::Union{Tuple,AbstractVector}) =
    sum_finite_axis(domain) !== nothing && isempty(domain)
empty_sum_axis(domain::SubstitutedSumVector) = empty_sum_axis(domain.source)
empty_sum_axis(domain::FamilyRange) = basis_domain_size(domain) == 0

function symbolic_sum_probe(f, indices)
    try
        return f(indices...)
    catch error
        error isa InterruptException && rethrow()
        return nothing
    end
end

function sum_summand(value)
    value isa Union{CanonicalExpr,ScalarValue} ||
        throw(ArgumentError("a bound sum summand must be a canonical expression or scalar"))
    return as_quantum_expression(value)
end

function empty_sum_expression(value, relations)
    value isa ScalarValue && return CanonicalExpr(0)
    value isa CanonicalExpr ||
        throw(ArgumentError("the summand must support symbolic indices to infer the type of an empty sum"))
    return retain_joint_scope(typed_ordered_zero((value,), relations), value.algebra)
end

validate_sum_expansion(summand, labels, relations) = nothing

"""
    expand(sum, [relations]; max_terms=4096)

Materialize a finite bound sum in domain order. Throw `ArgumentError` if
the sum exceeds `max_terms`. A sum over an infinite or unknown domain
returns unchanged.
"""
function expand(sum::BoundQuantumSum, relations::Relations=Relations(); max_terms::Integer=4096)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    labels = Tuple[]
    if !any(empty_sum_axis, sum.domains)
        enumerate_finite_labels!(labels, sum.domains, (), max_terms, sum_finite_axis) || return sum
    end
    validate_sum_expansion(sum.summand, labels, relations)
    if isempty(labels)
        return empty_sum_expression(symbolic_sum_probe(sum.summand, sum.indices), relations)
    end
    terms = map(label -> sum_summand(sum.summand(label...)), labels)
    scope = foldl((binding, term) -> merge_quantum_algebra(binding, term.algebra), terms; init=nothing)
    result = ordered_sum(terms, scope)
    quantum_endpoint_data(result)
    return result
end

"""Change a bound index's displayed name without changing the sum's value."""
function rename_index(sum::BoundQuantumSum, names::Pair{Symbol,Symbol})
    before, after = names
    position = findfirst(==(before), sum.names)
    position === nothing && throw(ArgumentError("the sum has no bound index $before"))
    before === after && return sum
    after in sum.names && throw(ArgumentError("bound index names must be distinct"))
    return BoundQuantumSum(sum.summand, Base.setindex(sum.names, after, position), sum.domains, sum.indices)
end

map_sum_scalars(f, value, scope=nothing) = value
map_sum_scalars(f, value::Symbolics.Num, scope) = f(value)
map_sum_scalars(f, value::Tuple, scope) = map(child -> map_sum_scalars(f, child, scope), value)
function map_sum_scalars(f, value::Complex{Symbolics.Num}, scope)
    a, b = f(real(value)), f(imag(value))
    return a isa Real && b isa Real ? complex(a, b) : a + im * b
end
map_sum_scalars(f, value::HalfIntegers, scope) = HalfIntegers(map_sum_scalars(f, value.lower, scope))
map_sum_scalars(f, value::FamilyRange, scope) =
    FamilyRange(map_sum_scalars(f, (value.lower, value.step, value.upper), scope)...,
                value.half_lattice, value.terminal_lattice)

function map_sum_scalars(f, value::ScalarQuotient, scope)
    arguments = map_sum_scalars(f, value.arguments, scope)
    return arguments === value.arguments ? value : guarded_divide(arguments...)
end

function map_sum_scalars(f, value::BasisKetLabel, scope)
    indices = map_sum_scalars(f, basis_indices(value), scope)
    return indices === basis_indices(value) ? value : BasisKetLabel(basis_reference(value), indices)
end

function map_sum_scalars(f, value::OperatorFamilyLabel, scope)
    indices = map_sum_scalars(f, operator_family_indices(value), scope)
    return indices === operator_family_indices(value) ? value : OperatorFamilyLabel(value.reference, indices)
end

function declared_label_family(algebra, label::OperatorFamilyLabel)
    algebra === nothing && return nothing
    families = get(getfield(algebra, :_members), :operator_families, (;))
    family = get(families, operator_family_name(label), nothing)
    return family isa DeclaredOperatorFamily && isequal(family.reference, label.reference) ? family : nothing
end

function map_sum_scalars(f, value::CanonicalExpr, scope)
    inherited = merge_quantum_algebra(scope, value.algebra)
    arguments = map_sum_scalars(f, value.arguments, inherited)
    arguments === value.arguments && return value
    if value.method === identity && only(arguments) isa CanonicalExpr
        return retain_joint_scope(only(arguments), inherited)
    end
    if value.method === (^) || value.method === (*) || is_held_binding(value.method)
        return retain_joint_scope(quantum_rebuild(value.method, arguments), value.algebra)
    end
    return CanonicalExpr(value.method, arguments, value.algebra)
end

function map_sum_scalars(f, value::Point, scope)
    arguments = map_sum_scalars(f, value.arguments, scope)
    arguments === value.arguments && return value
    value.method === delta && return delta(arguments...)
    value.method === conj && return conjugated_scalar(only(arguments))
    is_trace_scalar(value) && return trace_scalar(only(arguments))
    return rebuild_sum_point(value.method, value, arguments)
end

rebuild_sum_point(method, value, arguments) = Point(method, arguments, value.space, value.properties)

function map_sum_scalars(f, value::CanonicalLeaf, scope)
    arguments = map_sum_scalars(f, value.arguments, scope)
    arguments === value.arguments && return value
    if value.method === identity && length(arguments) == 1
        label = only(arguments)
        if label isa BasisKetLabel
            role = canonical_role(value.space)
            binding = role isa KetRole ? quantum_algebra_for(scope, role.system) : nothing
            family = declared_label_family(binding, label)
            family isa DeclaredBasisFamily && isequal(family.reference, basis_reference(label)) ||
                throw(ArgumentError("substituting a basis label requires its declared family scope"))
            return rebuild_sum_basis_leaf(value, family, basis_indices(label), arguments)
        elseif label isa OperatorFamilyLabel
            role = canonical_role(value.space)
            binding = role isa OperatorRole ? quantum_algebra_for(scope, role.system) : nothing
            family = declared_label_family(binding, label)
            family !== nothing ||
                throw(ArgumentError("substituting an operator-family parameter requires its declaration"))
            return only(family(operator_family_indices(label)...).arguments)
        elseif label isa Tuple && canonical_role(value.space) isa KetRole
            check_ket_indices(label)
        end
    end
    return rebuild_sum_leaf(value, arguments)
end

rebuild_sum_leaf(value::Map, arguments) =
    Map(value.method, arguments, value.space, value.signature, value.properties)

rebuild_sum_leaf(value::CanonicalAtom, arguments) = rebuild_atom(value, arguments)

rebuild_sum_basis_leaf(value::CanonicalAtom, family, indices, arguments) =
    only(family(indices...).arguments)

function rebuild_sum_basis_leaf(value::Map, family, indices, arguments)
    family.check_labels(indices...)
    return rebuild_sum_leaf(value, arguments)
end

struct SumScalarSubstitution{R}
    replacements::R
end

function (substitution::SumScalarSubstitution)(scalar)
    (; replacements) = substitution
    haskey(replacements, scalar) && return replacements[scalar]
    changed = Symbolics.substitute(scalar, replacements)
    literal = Symbolics.value(changed)
    return literal isa Number ? literal : changed
end

substitute_sum_scalars(value, replacements; scope=nothing) =
    map_sum_scalars(SumScalarSubstitution(replacements), value, scope)

substitute_sum_domain(domain, replacements) = substitute_sum_scalars(domain, replacements)
substitute_sum_domain(domain::Union{AbstractVector,SubstitutedSumVector}, replacements) =
    SubstitutedSumVector(domain, replacements)
substitute_sum_domain(domain::AbstractRange{<:Union{Integer,Rational,AbstractFloat}}, replacements) = domain
substitute_sum_domain(domain::Function, replacements) =
    (labels...) -> substitute_sum_call(domain, labels, replacements, substitute_sum_domain)

function substitute_sum_call(f, labels, replacements, apply)
    # A label may already contain values inserted by this substitution.
    # Shield those variables from substitution in the callback's free scalars.
    masked = Dict{Symbolics.Num,Symbolics.Num}()
    arguments = map_sum_scalars(labels, nothing) do scalar
        for variable in Symbolics.get_variables(scalar)
            key = Symbolics.Num(variable)
            haskey(replacements, key) || continue
            get!(masked, key) do
                Symbolics.variable(gensym(:label))
            end
        end
        return isempty(masked) ? scalar : Symbolics.substitute(scalar, masked)
    end
    value = apply(f(arguments...), replacements)
    isempty(masked) && return value
    return apply(value, Dict(private => key for (key, private) in masked))
end

substitute(sum::BoundQuantumSum, from, to) = substitute(sum, from, to, Relations())

"""
    substitute(sum, replacements::AbstractDict)

Replace free Symbolics variables in the summand and domain data. The bound
indices are private, so the replacement can use a variable with the same
name as a bound index without being captured.
"""
function substitute(sum::BoundQuantumSum, replacements::AbstractDict)
    all(keys(replacements)) do key
        key isa Symbolics.Num && SymbolicUtils.issym(Symbolics.value(key))
    end || throw(ArgumentError("bound sum substitution keys must be Symbolics variables"))
    all(value -> value isa Number, values(replacements)) ||
        throw(ArgumentError("bound sum substitutions require numeric or symbolic scalar values"))
    frozen = Dict(key => value for (key, value) in replacements if !any(index -> isequal(index, key), sum.indices))
    isempty(frozen) && return sum
    return substitute_sum(sum, frozen)
end

function substitute_sum(sum, frozen)
    domains = map(domain -> substitute_sum_domain(domain, frozen), sum.domains)
    summand = SubstitutedSumSummand(sum.summand, frozen)
    return BoundQuantumSum(summand, sum.names, domains, sum.indices)
end

"""A scoped fact that a symbolic basis index belongs to a summation domain."""
IndexMembership(domain) = Property(:index_membership, domain)

function collect_free_indices!(indices, value, from_index=false)
    value isa Spec && return collect_free_indices!(indices, value.operator, from_index)
    return indices
end

function collect_free_indices!(indices, value::Symbolics.Num, from_index=false)
    from_index || return collect_eigen_indices!(indices, Symbolics.value(value))
    union!(indices, Symbolics.Num.(Symbolics.get_variables(value)))
    return indices
end

function collect_free_indices!(indices, values::Union{Tuple,Vector}, from_index=false)
    for value in values
        collect_free_indices!(indices, value, from_index)
    end
    return indices
end

collect_free_indices!(indices, value::Complex{Symbolics.Num}, from_index=false) =
    collect_free_indices!(indices, (real(value), imag(value)), from_index)

collect_free_indices!(indices, label::OperatorFamilyLabel, from_index=false) =
    collect_free_indices!(indices, operator_family_indices(label), true)

collect_free_indices!(indices, label::BasisKetLabel, from_index=false) =
    collect_free_indices!(indices, basis_indices(label), true)

collect_free_indices!(indices, domain::FamilyRange, from_index=false) =
    collect_free_indices!(indices, (domain.lower, domain.step, domain.upper), true)

collect_free_indices!(indices, domain::HalfIntegers, from_index=false) =
    collect_free_indices!(indices, domain.lower, true)

function collect_free_indices!(indices, domain::SubstitutedSumVector, from_index=false)
    source = collect_free_indices!(Set{Symbolics.Num}(), domain.source, true)
    for index in source
        collect_free_indices!(indices, get(domain.replacements, index, index), true)
    end
    return indices
end

collect_free_indices!(indices, value::CanonicalExpr, from_index=false) =
    collect_free_indices!(indices, value.arguments, from_index)

collect_free_indices!(indices, value::ScalarQuotient, from_index=false) =
    collect_free_indices!(indices, value.arguments, from_index)

function collect_free_indices!(indices, value::CanonicalLeaf, from_index=false)
    if value.method === identity && canonical_role(value.space) isa KetRole
        return collect_free_indices!(indices, value.arguments, true)
    end
    return collect_free_indices!(indices, value.arguments, from_index)
end

function collect_free_indices!(indices, value::Point, from_index=false)
    index_arguments = value.method === delta || value.method === basis_vector
    return collect_free_indices!(indices, value.arguments, from_index || index_arguments)
end

function collect_free_indices!(indices, held::BoundQuantumSum, from_index=false)
    local_indices = Set{Symbolics.Num}()
    for (position, domain) in pairs(held.domains)
        axis = domain isa Function ? symbolic_sum_probe(domain, held.indices[1:position-1]) : domain
        collect_free_indices!(local_indices, axis, true)
    end
    body = symbolic_sum_probe(held.summand, held.indices)
    collect_free_indices!(local_indices, body, from_index)
    setdiff!(local_indices, held.indices)
    return union!(indices, local_indices)
end

"""Return the free symbolic labels in basis states, deltas and summation domains."""
free_indices(value) = collect_free_indices!(Set{Symbolics.Num}(), value)

concrete_sum_membership(domain, index) = nothing

function concrete_sum_membership(domain::Union{IntegerLattice,HalfIntegers,FamilyRange,
                                                UnitRange,StepRange,Base.OneTo}, index)
    index isa Union{Integer,Rational} || return nothing
    if domain isa FamilyRange
        axis = sum_finite_axis(domain)
        axis === nothing && return nothing
        return index in axis
    elseif domain isa HalfIntegers
        lower = Symbolics.value(domain.lower)
        lower isa Union{Integer,Rational} || return nothing
    end
    return domain isa Union{IntegerLattice,HalfIntegers} ?
           family_domain_accepts(domain, index) : index in domain
end

function concrete_sum_membership(domain::Tuple, index)
    index isa Union{Integer,Rational,Symbol} || return nothing
    all(item -> Symbolics.value(item) isa Union{Integer,Rational,Symbol}, domain) || return nothing
    count_matches = count(item -> isequal(Symbolics.value(item), index), domain)
    return count_matches <= 1 ? count_matches == 1 : :multiple
end

distinct_sum_axis(axis) = axis isa Union{IntegerLattice,HalfIntegers,FamilyRange,
                                        UnitRange,StepRange,Base.OneTo,Symbol,Spec}
distinct_sum_axis(axis::Tuple) = allunique(axis)

function sum_target_membership(held, target, relations)
    length(target) == length(held.indices) || return nothing
    target_indices = collect_free_indices!(Set{Symbolics.Num}(), target, true)
    any(in(target_indices), held.indices) && return nothing
    for (position, index) in pairs(target)
        domain = held.domains[position]
        axis = domain isa Function ? symbolic_sum_probe(domain, target[1:position-1]) : domain
        axis === nothing && return nothing
        known = concrete_sum_membership(axis, Symbolics.value(index))
        known === false && return false
        known === :multiple && return nothing
        if known === nothing
            distinct_sum_axis(axis) || return nothing
            applies = condition_status(Assumption(index, IndexMembership(axis)), relations)
            applies === Contradicted && return false
            applies === Established || return nothing
        end
    end
    return true
end

function sum_delta_replacement(atom, index)
    atom isa Point && atom.method === delta || return nothing
    left, right = atom.arguments
    isequal(left, index) && return right
    return isequal(right, index) ? left : nothing
end

function sum_delta_target(value, held)
    atom = value isa CanonicalExpr && value.method === identity ? only(value.arguments) : value
    if length(held.indices) == 1
        replacement = sum_delta_replacement(atom, only(held.indices))
        return replacement === nothing ? nothing : (replacement,)
    end
    atom isa Point && atom.method === indexed_tensor_coefficient &&
        length(atom.arguments) == length(held.indices) || return nothing
    target = map(held.indices) do index
        matches = filter(!isnothing, map(factor -> sum_delta_replacement(factor, index), atom.arguments))
        return length(matches) == 1 ? only(matches) : nothing
    end
    return any(isnothing, target) ? nothing : target
end

function sum_overlap_coordinates(bound, other, indices)
    matches = map(index -> findall(isequal(index), bound), indices)
    all(positions -> length(positions) == 1, matches) || return nothing
    positions = map(only, matches)
    remaining = filter(position -> !(position in positions), eachindex(bound))
    target = map(position -> other[position], positions)
    residual = delta(Tuple(bound[position] for position in remaining),
                     Tuple(other[position] for position in remaining))
    return target, residual
end

function sum_overlap_contraction(left, right, scope, held)
    left.method === adjoint || return nothing
    bra = only(left.arguments)
    for algebra in quantum_bindings(scope), rule in algebra.actions
        rule isa BasisActionRule && rule.operator === nothing &&
            rule.family isa DeclaredBasisFamily && rule.family.orthonormal || continue
        a = basis_ket_labels(bra, rule)
        b = basis_ket_labels(right, rule)
        (a === nothing || b === nothing) && continue
        contraction = sum_overlap_coordinates(a, b, held.indices)
        contraction === nothing && (contraction = sum_overlap_coordinates(b, a, held.indices))
        contraction === nothing || return contraction
    end
    return nothing
end

function sum_contraction(body, held)
    target = sum_delta_target(body, held)
    target === nothing || return (target, 1)
    scalar = if body isa CanonicalExpr && body.method === (*)
        coefficients = filter(term -> !any(is_exposed_path, local_quantum_paths(term)), body.arguments)
        maps = filter(term -> !(term in coefficients), body.arguments)
        if length(maps) == 2
            overlap = sum_overlap_contraction(first(maps), last(maps), body.algebra, held)
            if overlap !== nothing
                target, residual = overlap
                return target, foldl(*, coefficients; init=residual)
            end
        end
        isempty(maps) || return nothing
        coefficients
    elseif body isa Point && body.method === evaluate && first(body.arguments).method === multiplication
        last(body.arguments)
    elseif body isa Point && body.method === (*)
        body.arguments
    else
        return nothing
    end
    for (position, factor) in pairs(scalar)
        target = sum_delta_target(factor, held)
        target === nothing && continue
        rest = (scalar[1:position-1]..., scalar[position+1:end]...)
        return target, isempty(rest) ? 1 : foldl(*, rest)
    end
    return nothing
end

sum_body_simplify(body, relations) = body
sum_body_simplify(body::CanonicalExpr, relations) = simplify(body, relations)
sum_body_simplify(body::Point, relations) = simplify(body, relations; max_terms=0)
sum_body_simplify(held, body, relations) = sum_body_simplify(body, relations)

function simplify_bound_sum(held, relations)
    body = symbolic_sum_probe(held.summand, held.indices)
    spectral = spectral_sum_value(held, body, relations)
    spectral === nothing || return spectral
    contraction = sum_contraction(body, held)
    if contraction !== nothing
        target, weight = contraction
        membership = sum_target_membership(held, target, relations)
        membership === false && return 0
        if membership === true
            replacements = Dict(index => value for (index, value) in zip(held.indices, target))
            return sum_body_simplify(substitute_sum_scalars(weight, replacements), relations)
        end
    end
    reduced = sum_body_simplify(held, body, relations)
    reduced isa ScalarValue && is_additive_zero(reduced) && return reduced
    isequal(reduced, body) && return held
    summand = (labels...) -> substitute_sum_scalars(reduced, Dict(zip(held.indices, labels)))
    return BoundQuantumSum(summand, held.names, held.domains, held.indices)
end

"""Apply a bound sum's index identities without enumerating its domains."""
simplify(held::BoundQuantumSum, relations::Relations) = simplify_bound_sum(held, relations)

simplify(held::BoundQuantumSum; relations::Relations=Relations()) = simplify(held, relations)
