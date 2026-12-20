import Base: sum

struct BoundQuantumSum{F}
    summand::F
    names::Tuple{Vararg{Symbol}}
    domains::Tuple
    indices::Tuple{Vararg{Symbolics.Num}}
end

struct SubstitutedSumVector{D,R}
    source::D
    replacements::R
end

"""
    sum(f, name::Symbol, domain)
    sum(f, names::Tuple{Vararg{Symbol}}, domains::Tuple)

Hold a sum without iterating its domains. Use a `do` block to define the
summand. Each dependent domain is a function of the preceding indices in
their written order.

```julia
sum((:j, :m), (0:2, j -> -j:j)) do j, m
    j^2 + m^2
end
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
map_sum_scalars(f, value::Complex{Symbolics.Num}, scope) = complex(f(real(value)), f(imag(value)))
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

function map_sum_scalars(f, value::CanonicalExpr, scope)
    inherited = merge_quantum_algebra(scope, value.algebra)
    arguments = map_sum_scalars(f, value.arguments, inherited)
    return arguments === value.arguments ? value : CanonicalExpr(value.method, arguments, value.algebra)
end

function map_sum_scalars(f, value::Point, scope)
    arguments = map_sum_scalars(f, value.arguments, scope)
    return arguments === value.arguments ? value : Point(value.method, arguments, value.space, value.properties)
end

function map_sum_scalars(f, value::Map, scope)
    arguments = map_sum_scalars(f, value.arguments, scope)
    arguments === value.arguments && return value
    if value.method === identity && length(arguments) == 1
        label = only(arguments)
        if label isa BasisKetLabel
            role = canonical_role(value.space)
            binding = role isa KetRole ? quantum_algebra_for(scope, role.system) : nothing
            family = binding === nothing ? nothing : get(getfield(binding, :_members).families, basis_name(label), nothing)
            family isa DeclaredBasisFamily && isequal(family.reference, basis_reference(label)) ||
                throw(ArgumentError("substituting a basis label requires its declared family scope"))
            family.check_labels(basis_indices(label)...)
        elseif label isa Tuple && canonical_role(value.space) isa KetRole
            check_ket_indices(label)
        end
    end
    return Map(value.method, arguments, value.space, value.signature, value.properties)
end

function substitute_sum_scalars(value, replacements)
    return map_sum_scalars(value, nothing) do scalar
        changed = Symbolics.substitute(scalar, replacements)
        literal = Symbolics.value(changed)
        return literal isa Number ? literal : changed
    end
end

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
    domains = map(domain -> substitute_sum_domain(domain, frozen), sum.domains)
    summand = (labels...) -> substitute_sum_call(sum.summand, labels, frozen, substitute_sum_scalars)
    return BoundQuantumSum(summand, sum.names, domains, sum.indices)
end
