"""The guarantee that a scalar has unit modulus."""
UnitModulus() = Property(:unit_modulus)

"""An upper bound on a real scalar."""
AtMost(upper::Real) = Property(:at_most, upper)

"""
    unit_phase(angle[, relations])

The scalar exp(i angle), keeping the angle and its real-membership requirement.
"""
function unit_phase(angle, relations::Relations=Relations())
    if angle isa Number && is_concrete_scalar(angle)
        isfinite(angle) || throw(ArgumentError("a unit phase requires a finite angle"))
    end
    condition = Assumption(angle, Membership(RealField()))
    condition_status(condition, relations) === Contradicted &&
        throw(ArgumentError("a unit phase requires a real angle"))
    return Point(unit_phase, (angle,), ComplexField(), (UnitModulus(),))
end

operation_requirements(::typeof(unit_phase), arguments::Tuple) =
    (Assumption(only(arguments), Membership(RealField())),)

rebuild_constructed(::typeof(unit_phase), value::Point, arguments, relations) =
    unit_phase(only(arguments), relations)

construct_core_term(::typeof(unit_phase), arguments::Tuple{Any}) = unit_phase(only(arguments))

function show_constructed(io::IO, ::typeof(unit_phase), value::Point)
    print(io, "cis(")
    show(io, only(value.arguments))
    print(io, ')')
end

function require_quantum_role(expr, role, relations)
    expr isa CanonicalExpr && quantum_role(expr, relations) === role ||
        throw(ArgumentError("expected a canonical $(role)"))
    return nothing
end

"""The squared norm of the original, possibly unnormalized, ket."""
function squared_norm(state, relations::Relations=Relations())
    require_quantum_role(state, :ket, relations)
    return simplify(state' * state, relations)
end

function expectation_expression(state, evolution, effect, relations)
    require_quantum_role(state, :ket, relations)
    require_quantum_role(effect, :operator, relations)
    if evolution !== nothing
        require_quantum_role(evolution, :operator, relations)
    end
    expression = evolution === nothing ? state' * effect * state :
                 state' * evolution' * effect * evolution * state
    endpoints = quantum_endpoint_data(expression)
    isempty(endpoints.inputs) && isempty(endpoints.outputs) ||
        throw(DimensionMismatch("measurement operators must act on the ket's systems"))
    return expression
end

"""
    expectation(state, effect[, relations])
    expectation(state, evolution, effect[, relations])

Evaluate the expectation of an operator in the supplied ket, optionally after
evolution. The ket keeps its original scale.
"""
function expectation(state, effect, relations::Relations=Relations())
    return simplify(expectation_expression(state, nothing, effect, relations), relations)
end

function expectation(state, evolution, effect, relations::Relations=Relations())
    return simplify(expectation_expression(state, evolution, effect, relations), relations)
end

function require_measurement_guarantees(expression, state, evolution, projector, relations)
    isempty(domain_conditions(expression, relations)) ||
        throw(ArgumentError("measurement domain conditions are unresolved"))
    permitted(state, Normalized(), relations) ||
        throw(ArgumentError("measurement requires a normalized input ket"))
    permitted(evolution, Unitary(), relations) ||
        throw(ArgumentError("measurement requires unitary evolution"))
    permitted(projector, OrthogonalProjection(), relations) ||
        throw(ArgumentError("measurement requires an orthogonal projection"))
    return nothing
end

function probability_difference(probability, relations)
    probability isa CanonicalExpr && return simplify(1 - probability, relations)
    return normalize_quantum_scalar(evaluate(addition(ComplexField()), (1, -probability), relations))
end

function verify_concrete_agreement(left, right)
    left isa Number && right isa Number && is_concrete_scalar(left) && is_concrete_scalar(right) ||
        return nothing
    (left == right || isapprox(left, right)) ||
        throw(ArgumentError("concrete expectation and projected norm disagree"))
    return nothing
end

function verify_concrete_probability(value)
    value isa Number && is_concrete_scalar(value) || return nothing
    iszero(imag(value)) && zero(real(value)) <= real(value) <= one(real(value)) ||
        throw(ArgumentError("a concrete measurement probability must lie between zero and one"))
    return nothing
end

function measurement_outcome_scope(probability, norm, relations)
    verify_concrete_probability(probability)
    verify_concrete_agreement(probability, norm)
    scoped = extend(relations, Assumption(probability, Nonnegative()),
                    Assumption(probability, AtMost(1)))
    return comparable(norm, probability) ? extend(scoped, Equation(norm, probability)) : scoped
end

# Keep the single-system map data available for step-by-step inspection.
function single_measurement_details(result, state, evolution, projector, complement)
    relations = result.relations
    chain = generate_map(result.expression, relations)
    evolved = generate_map(evolution, relations) ∘ generate_map(state, relations)
    P, Q = generate_map(projector, relations), generate_map(complement, relations)
    pairing = canonical_role(P.space).pairing
    property = OrthogonalProjection(pairing)
    relations = extend(relations, Assumption(P, property), Assumption(Q, property))
    law = Equation(adjoint(P, pairing, pairing; relations) ∘ P, P)
    complement_law = Equation(adjoint(Q, pairing, pairing; relations) ∘ Q, Q)
    relations = extend(relations, law, complement_law)
    evolved_adjoint = adjoint(evolved, pairing_data(ComplexField()), pairing; relations)
    gram = evolved_adjoint ∘ (law.left ∘ evolved)
    reduced_gram = evolved_adjoint ∘ (law.right ∘ evolved)
    scalar = normalize_quantum_scalar(evaluate(chain, 1, relations))
    relations = measurement_outcome_scope(result.probability, scalar, relations)
    relations = extend(relations, Assumption(scalar, Nonnegative()), Assumption(scalar, AtMost(1)))
    return (; result..., map=chain, scalar, gram, reduced_gram, projection_law=law, complement_law,
            relations)
end

"""
    measurement(state, evolution, projector[, relations])

Measure a normalized ket after unitary evolution with an orthogonal projection.
Return both outcome probabilities and their projected kets at their original scales.
"""
function measurement(state, evolution, projector, relations::Relations=Relations())
    expression = expectation_expression(state, evolution, projector, relations)
    require_measurement_guarantees(expression, state, evolution, projector, relations)
    evolved = evolution * state
    other = quantum_identity_on(projector, relations) - projector
    projected, complementary_projected = projector * evolved, other * evolved
    probability = expectation(state, evolution, projector, relations)
    complement = probability_difference(probability, relations)
    raw_squared_norm = squared_norm(projected, relations)
    scoped = measurement_outcome_scope(probability, raw_squared_norm, relations)
    scoped = measurement_outcome_scope(complement, squared_norm(complementary_projected, relations),
                                       scoped)
    result = (; expression, scalar=probability, probability, projected, complementary_projected,
              squared_norm=probability, raw_squared_norm, complement,
              complementary_squared_norm=complement, relations=scoped)
    return requires_joint_path(expression) ? result :
           single_measurement_details(result, state, evolution, projector, other)
end
