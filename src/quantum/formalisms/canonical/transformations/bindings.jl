import Base: prod

struct BoundExpression
    body::CanonicalExpr
    index::Symbolics.Num
    name::Symbol
    domain
    reversed::Bool
    source_index::Union{Nothing,Symbolics.Num}
end

# Fresh internal binders have no caller-supplied index. The source identity
# of a public binder is metadata, outside equality, hashing and free indices.
BoundExpression(body, index, name, domain, reversed) =
    BoundExpression(body, index, name, domain, reversed, nothing)

is_held_binding(method) = method === prod || method === integral || method === propagator

function bound_expression(method, data::BoundExpression, scope=data.body.algebra)
    body = data.body
    endpoints = quantum_endpoint_data(body)
    if method === prod
        same_joint_boundaries(endpoints.inputs, endpoints.outputs) &&
            full_quantum_operator_domain(body) ||
            throw(DimensionMismatch("a held product requires scalar factors or full-domain endomorphisms"))
    elseif method === propagator
        check_propagator_data(data, endpoints)
    else
        all(data.domain) do endpoint
            endpoint isa Real && belongs(endpoint, RealField())
        end || throw(ArgumentError("integral limits must be real scalars"))
    end
    return CanonicalExpr(method, (data,), merge_quantum_algebra(scope, body.algebra))
end

function hold_expression(method, value, index, domain)
    SymbolicUtils.issym(Symbolics.value(index)) ||
        throw(ArgumentError("bound indices must be atomic symbolic variables"))
    name = Symbolics.getname(Symbolics.value(index))
    fresh = Symbolics.variable(gensym(name))
    # Only the body lies inside the binding. Limits can refer to an outer index.
    body = substitute_sum_scalars(as_quantum_expression(value), Dict(index => fresh))
    return bound_expression(method, BoundExpression(body, fresh, name, domain, false, index))
end

ordered_product_domain(domain, body) = domain
ordered_product_domain(domain::AbstractVector, body) = Tuple(domain)
ordered_product_domain(domain::AbstractRange, body) = domain

function ordered_product_domain(domain::AbstractSet, body)
    quantum_role(body) === :scalar ||
        throw(ArgumentError("an operator product requires an ordered domain"))
    return Tuple(domain)
end

function ordered_product_domain(domain::AbstractDict, body)
    throw(ArgumentError("a held product domain must supply labels in order"))
end

"""
    prod(body, index::Symbolics.Num, domain)

Hold a product of scalars or endomorphisms on fixed support. A finite
expansion multiplies factors in the supplied order, including repeated labels.
Use [`index_range`](@ref) for symbolic range endpoints.
"""
prod(body::Union{CanonicalExpr,ScalarValue}, index::Symbolics.Num, domain) =
    hold_expression(prod, body, index, ordered_product_domain(domain, as_quantum_expression(body)))

"""
    integral(body, variable::Symbolics.Num, (lower, upper))

Hold a continuous integral with the same quantum endpoints as its body.
The variable is local to the body, and both limits are in the enclosing scope.
Call `simplify` to reduce a constant integrand or equal limits.
"""
integral(body::Union{CanonicalExpr,ScalarValue}, index::Symbolics.Num, limits::Tuple{Any,Any}) =
    hold_expression(integral, body, index, limits)

function rename_index(expr::CanonicalExpr, names::Pair{Symbol,Symbol})
    is_held_binding(expr.method) || throw(ArgumentError("the expression has no bound index"))
    data = only(expr.arguments)
    before, after = names
    before === data.name || throw(ArgumentError("the expression has no bound index $before"))
    before === after && return expr
    return bound_expression(expr.method,
                            BoundExpression(data.body, data.index, after, data.domain, data.reversed, data.source_index),
                            expr.algebra)
end

bound_domain_identity(domain) = (:value, domain)
bound_domain_identity(domain::Union{FamilyRange,HalfIntegers}) =
    (:basis_domain, basis_domain_key(domain))

function Base.isequal(left::BoundExpression, right::BoundExpression)
    left === right && return true
    left.reversed == right.reversed &&
        isequal(bound_domain_identity(left.domain), bound_domain_identity(right.domain)) ||
        return false
    isequal(left.index, right.index) && return isequal(left.body, right.body)
    # Compare bodies after binding both to the same fresh variable.
    comparable_index = Symbolics.variable(gensym(:bound))
    a = substitute_sum_scalars(left.body, Dict(left.index => comparable_index))
    b = substitute_sum_scalars(right.body, Dict(right.index => comparable_index))
    return isequal(a, b)
end

const BOUND_HASH_INDEX = Symbolics.variable(Symbol("##held-expression-bound-index##"))

function Base.hash(data::BoundExpression, seed::UInt)
    body = substitute_sum_scalars(data.body, Dict(data.index => BOUND_HASH_INDEX))
    return hash((body, bound_domain_identity(data.domain), data.reversed), seed)
end

function contains_bound_product(expr::CanonicalExpr)
    expr.method === prod && return true
    (expr.method === identity || is_held_binding(expr.method)) && return false
    return any(arg -> arg isa CanonicalExpr && contains_bound_product(arg), expr.arguments)
end

function collect_free_indices!(indices, data::BoundExpression, from_index=false)
    collect_free_indices!(indices, data.domain, true)
    body_indices = collect_free_indices!(Set{Symbolics.Num}(), data.body, true)
    delete!(body_indices, data.index)
    return union!(indices, body_indices)
end

function binding_occurs(index, value)
    return index in collect_free_indices!(Set{Symbolics.Num}(), value, true)
end

function freshen_bound_index(body, index, name, replacements)
    any(value -> binding_occurs(index, value), replacements) || return body, index
    fresh = Symbolics.variable(gensym(name))
    return substitute_sum_scalars(body, Dict(index => fresh)), fresh
end

function map_sum_scalars(f, data::BoundExpression, scope)
    domain = map_sum_scalars(f, data.domain, scope)
    body = map_sum_scalars(f, data.body, scope)
    body === data.body && domain === data.domain && return data
    return BoundExpression(body, data.index, data.name, domain, data.reversed, data.source_index)
end

function map_sum_scalars(f::SumScalarSubstitution, data::BoundExpression, scope)
    replacements = f.replacements
    domain = substitute_sum_domain(data.domain, replacements)
    body, index = freshen_bound_index(data.body, data.index, data.name, values(replacements))
    if haskey(replacements, data.index)
        replacements = Dict(key => value for (key, value) in replacements if !isequal(key, data.index))
    end
    body = isempty(replacements) ? body : substitute_sum_scalars(body, replacements; scope)
    body === data.body && domain === data.domain && return data
    return BoundExpression(body, index, data.name, domain, data.reversed, data.source_index)
end

strip_quantum_scope(data::BoundExpression) = data
full_quantum_operator_domain(data::BoundExpression) = full_quantum_operator_domain(data.body)
check_quantum_system(data::BoundExpression, space) = check_quantum_system(data.body, space)
contains_operator_adjoint_syntax(::BoundExpression) = false
contains_symbolic_operator_adjoint(::BoundExpression) = false

domain_conditions(data::BoundExpression, relations::Relations=Relations()) =
    unique_declarations((domain_conditions(data.domain, relations)...,
                         joint_domain_conditions(data.body, relations)...))

function adjoint_bound_expression(expr, adjoint_body)
    data = only(expr.arguments)
    reversed = expr.method === integral ? false : !data.reversed
    return bound_expression(expr.method,
                            BoundExpression(adjoint_body, data.index, data.name, data.domain, reversed, data.source_index),
                            expr.algebra)
end

function bound_expression_identity(expr, relations)
    inputs = quantum_endpoint_data(expr).inputs
    isempty(inputs) && return CanonicalExpr(1)
    identities = map(boundary -> ordered_identity(boundary, relations), inputs)
    return retain_joint_scope(unchecked_quantum_product(identities...), expr.algebra)
end

function materialize_bound_product(expr, remaining, relations)
    data = only(expr.arguments)
    axis = sum_finite_axis(data.domain)
    axis === nothing && return expr
    factors = CanonicalExpr[]
    for label in axis
        remaining[] > 0 || throw(ArgumentError("the bound product exceeds max_terms"))
        remaining[] -= 1
        factor = substitute_sum_scalars(data.body, Dict(data.index => label); scope=expr.algebra)
        same_joint_endpoints(data.body, factor) && full_quantum_operator_domain(factor) ||
            throw(DimensionMismatch("a product factor changes the held product's endpoints"))
        push!(factors, materialize_bound_products(factor, remaining, relations))
    end
    isempty(factors) && return bound_expression_identity(expr, relations)
    data.reversed && reverse!(factors)
    return retain_joint_scope(checked_quantum_product(factors...), expr.algebra)
end

function materialize_bound_products(expr::CanonicalExpr, remaining, relations)
    expr.method === prod && return materialize_bound_product(expr, remaining, relations)
    (expr.method === identity || is_held_binding(expr.method)) && return expr
    children = map(expr.arguments) do term
        term isa CanonicalExpr ? materialize_bound_products(term, remaining, relations) : term
    end
    children === expr.arguments && return expr
    return retain_joint_scope(quantum_rebuild(expr.method, children), expr.algebra)
end

function simplify_bound_expression(expr, relations)
    data = only(expr.arguments)
    expr.method === propagator && return simplify_propagator(expr, relations)
    if expr.method === integral
        lower, upper = data.domain
        width = bound_interval_width(lower, upper, relations)
        width === nothing && return nothing
        if is_additive_zero(width)
            full_quantum_operator_domain(data.body) || return nothing
            return selected_zero(expr)
        end
        binding_occurs(data.index, data.body) && return nothing
        return retain_joint_scope(basis_literal(width) * data.body, expr.algebra)
    end
    axis = sum_finite_axis(data.domain)
    axis === nothing && return nothing
    return isempty(axis) ? bound_expression_identity(expr, relations) : nothing
end

function bound_interval_width(lower, upper, relations)
    width = contraction_arithmetic(-, upper, lower)
    return width === nothing ? nothing : related_quantum_scalar(width, relations)
end
