import Symbolics: terms

abstract type QuantumSelectionPattern end

struct QuantumWildcard <: QuantumSelectionPattern end

struct QuantumSelectionCall{F,A<:Tuple} <: QuantumSelectionPattern
    method::F
    arguments::A
end

"""
    @...

Match one subtree in a `find` or `terms` selector. Products and sums
match their flattened operands in written order.

```julia
find(H, cos(A * @...))
terms(H; proportional_to=cos(@...))
```
"""
macro var"..."()
    return :(QuantumWildcard())
end

const QuantumSelectionLiteral = Union{CanonicalExpr,ScalarValue}

function selection_operands(method, value)
    method in ((+), (*)) || return (value,)
    value isa Union{CanonicalExpr,QuantumSelectionCall} && value.method === method ||
        return (value,)
    return value.arguments
end

function binary_selection_call(method, a, b)
    method === (-) && return binary_selection_call(+, a, QuantumSelectionCall(-, (b,)))
    return QuantumSelectionCall(method, (selection_operands(method, a)..., selection_operands(method, b)...))
end

for method in (:+, :-, :*)
    @eval begin
        Base.$method(a::QuantumSelectionPattern, b::QuantumSelectionPattern) =
            binary_selection_call($method, a, b)
        Base.$method(a::QuantumSelectionPattern, b::QuantumSelectionLiteral) =
            binary_selection_call($method, a, b)
        Base.$method(a::QuantumSelectionLiteral, b::QuantumSelectionPattern) =
            binary_selection_call($method, a, b)
    end
end

for method in (:cos, :sin, :exp, :adjoint, :-)
    @eval Base.$method(a::QuantumSelectionPattern) = QuantumSelectionCall($method, (a,))
end

quantum_selection_match(expr::CanonicalExpr, pattern) =
    quantum_selection_match(expr, pattern, expr.algebra)

quantum_selection_match(::CanonicalExpr, ::QuantumWildcard, scope) = true
quantum_selection_match(expr::CanonicalExpr, method::Function, scope) = expr.method === method
quantum_selection_match(expr::CanonicalExpr, value::ScalarValue, scope) =
    expr.method === identity && isequal(only(expr.arguments), value)

function quantum_selection_match(expr::CanonicalExpr, pattern::CanonicalExpr, scope)
    same_rewrite_order(expr, pattern) || return false
    systems = canonical_expression_systems(expr)
    active_scope = substitution_scope(merge_quantum_algebra(scope, expr.algebra), systems)
    pattern_scope = substitution_scope(pattern.algebra, systems)
    return all(quantum_bindings(pattern_scope)) do binding
        any(local_binding -> same_quantum_binding(local_binding, binding), quantum_bindings(active_scope))
    end
end

function quantum_selection_match(expr::CanonicalExpr, pattern::QuantumSelectionCall, scope)
    expr.method === pattern.method && length(expr.arguments) == length(pattern.arguments) || return false
    scope = merge_quantum_algebra(scope, expr.algebra)
    return all(zip(expr.arguments, pattern.arguments)) do (operand, target)
        operand isa CanonicalExpr && quantum_selection_match(operand, target, scope)
    end
end

const QuantumSelector = Union{QuantumSelectionLiteral,QuantumSelectionPattern,Function}

function selected_quantum_scope(expr, scope)
    active_scope = substitution_scope(scope, canonical_expression_systems(expr))
    return retain_joint_scope(expr, active_scope)
end

function find_quantum_nodes!(matches, expr, pattern, scope)
    scope = merge_quantum_algebra(scope, expr.algebra)
    if quantum_selection_match(expr, pattern, scope) && !any(item -> same_rewrite_order(item, expr), matches)
        push!(matches, selected_quantum_scope(expr, scope))
    end
    expr.method === identity && return matches
    for child in expr.arguments
        child isa CanonicalExpr && find_quantum_nodes!(matches, child, pattern, scope)
    end
    return matches
end

"""
    find(expr::QExpr, selector)

Return the distinct matching quantum subexpressions in preorder. A function
selector matches the call head. An expression selector matches written
operands and their algebra scope. Wildcard selectors match one subtree per
`@...`. Named atoms and scalar coefficients are leaves, and metadata is
ignored. No rewriting occurs.
"""
find(expr::CanonicalExpr, selector::QuantumSelector) =
    find_quantum_nodes!(CanonicalExpr[], expr, selector, nothing)

function zero_operator_factor(expr::CanonicalExpr)
    expr.method === adjoint && return zero_operator_factor(only(expr.arguments))
    return zero_operator_atom(quantum_leaf(expr))
end

function quantum_term_coefficient(term)
    relations = Relations()
    if term.method === identity
        atom = only(term.arguments)
        is_additive_zero(atom) && isempty(joint_domain_conditions(term, relations)) &&
            return 0, CanonicalExpr[]
    end
    weight, word = ordered_weight_and_word(term, relations)
    if any(zero_operator_factor, word) && isempty(joint_domain_conditions(term, relations))
        return 0, word
    end
    return weight, word
end

function quantum_word_selection_match(weight, word, selectors, scope)
    (isempty(word) || is_additive_zero(weight)) && return false
    body = quantum_rebuild(*, word)
    return any(selector -> quantum_selection_match(body, selector, scope), selectors)
end

"""
    coefficient(term::QExpr)

Return the scalar prefactor of an individual term, including any unary
minus. A term containing a typed zero operator returns zero when its
domain conditions are established. Use `terms` first to inspect the
summands of an operator sum.
"""
function coefficient(term::CanonicalExpr)
    term.method === (+) && !scalar_weight_syntax(term) &&
        throw(ArgumentError("coefficient requires one term; use terms to select summands"))
    return first(quantum_term_coefficient(term))
end

coefficient(value::ScalarValue) = value

"""
    operator_properties(atom::QExpr)

Return the immutable tuple of declared properties on a named operator,
including a member of a parameterized operator family. Declarations are
normalized, so a unitary declaration appears as isometry and coisometry.
Inspect each returned `Property` through its public `.predicate` and
`.parameters` fields. An explicit adjoint must first be unwrapped with
`atom'`.
"""
operator_properties(value) = throw(ArgumentError("operator_properties requires a named operator atom"))

function operator_properties(expr::CanonicalExpr)
    atom = quantum_leaf(expr)
    if atom !== nothing && canonical_role(atom) isa Union{OperatorRole,RestrictedOperatorRole} &&
       canonical_label(atom) isa Union{Symbol,OperatorFamilyLabel}
        return atom.properties
    end
    throw(ArgumentError("operator_properties requires a named operator atom"))
end

"""
    is_identity_operator(factor)

Test whether a factor is a typed operator identity. Its explicit adjoint
also counts as an identity.
"""
is_identity_operator(value) = false

function is_identity_operator(expr::CanonicalExpr)
    expr.method === adjoint && return is_identity_operator(only(expr.arguments))
    return identity_operator_atom(quantum_leaf(expr))
end

function local_inspection_operator(expr::CanonicalExpr)
    atom = quantum_leaf(expr)
    return atom !== nothing && canonical_role(atom) isa OperatorRole &&
           !has_restricted_domain(atom) && length(canonical_expression_systems(expr)) == 1
end

"""
    is_adjoint_factor(factor)

Test whether a factor is an explicit adjoint of one local operator atom.
Use `factor'` to recover the atom and inspect its declared properties.
"""
is_adjoint_factor(value) = false

function is_adjoint_factor(expr::CanonicalExpr)
    expr.method === adjoint || return false
    operand = only(expr.arguments)
    return operand isa CanonicalExpr && local_inspection_operator(operand) &&
           structural_adjoint_path(operand)
end

function inspected_operator_factor(factor, scope)
    if local_inspection_operator(factor) || is_adjoint_factor(factor)
        return selected_quantum_scope(factor, scope)
    elseif factor.method === (+)
        throw(ArgumentError("operator_factors requires one expanded term. Use terms to select summands"))
    elseif factor.method === adjoint
        throw(ArgumentError("operator_factors requires individual adjoint factors. Use the ordinary adjoint on the operand first"))
    elseif factor.method === (^)
        throw(ArgumentError("operator_factors cannot inspect a held power. Substitute a nonnegative integer exponent first"))
    end
    throw(ArgumentError("operator_factors requires local operator atoms and their adjoints"))
end

"""
    operator_factors(term)

Return the local operator factors of one expanded term as a tuple in written
order. Use [`coefficient`](@ref) separately to obtain its scalar prefactor.
A scalar has no operator factors. Repeated factors, explicit identities
and typed zeros remain in the tuple so their support stays available.
Call `expand` before inspecting products of operator sums. Apply the ordinary
adjoint before inspecting the adjoint of a product.
"""
operator_factors(value) = throw(ArgumentError("operator_factors requires a canonical operator term or scalar"))

function operator_factors(value::ScalarValue)
    belongs(value, ComplexField()) ||
        throw(ArgumentError("operator_factors requires a canonical operator term or scalar"))
    return ()
end

function operator_factors(term::CanonicalExpr)
    _, word = ordered_weight_and_word(term, Relations())
    return Tuple(inspected_operator_factor(factor, term.algebra) for factor in word)
end

"""
    terms(expr::QExpr; proportional_to=nothing)

Return the written top-level summands, or the expression itself as one
term. When supplied, `proportional_to` matches the ordered body after
removing its scalar prefactor. Returned terms keep their original
coefficients and order.
"""
function terms(expr::CanonicalExpr; proportional_to=nothing)
    summands = expr.method === (+) ?
               CanonicalExpr[selected_quantum_scope(term, expr.algebra) for term in expr.arguments] :
               CanonicalExpr[expr]
    proportional_to === nothing && return summands
    proportional_to isa QuantumSelector ||
        throw(ArgumentError("proportional_to requires a quantum expression, wildcard pattern, or function"))
    return filter(summands) do term
        scalar, word = quantum_term_coefficient(term)
        return quantum_word_selection_match(scalar, word, (proportional_to,), term.algebra)
    end
end
