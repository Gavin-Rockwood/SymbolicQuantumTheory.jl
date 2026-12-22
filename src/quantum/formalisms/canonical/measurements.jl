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
    return simplify(unchecked_quantum_product(lazy_quantum_adjoint(state), state), relations)
end

function expectation_expression(state, evolution, effect, relations, adjoint_of=adjoint)
    require_quantum_role(state, :ket, relations)
    require_quantum_role(effect, :operator, relations)
    if evolution !== nothing
        require_quantum_role(evolution, :operator, relations)
    end
    bra = adjoint_of(state)
    # Validate the complete scalar sandwich below rather than its partial products.
    expression = evolution === nothing ? unchecked_quantum_product(bra, effect, state) :
                 unchecked_quantum_product(bra, adjoint_of(evolution), effect, evolution, state)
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
    return simplify(expectation_expression(state, nothing, effect, relations, lazy_quantum_adjoint), relations)
end

function expectation(state, evolution, effect, relations::Relations=Relations())
    return simplify(expectation_expression(state, evolution, effect, relations, lazy_quantum_adjoint), relations)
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
    return normalize_quantum_scalar(add_quantum_scalars(1, negate_quantum_scalar(probability, relations), relations))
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

# The symbolic result supports ordinary property access and display. The
# formal evidence shares one realization when a caller inspects it.
struct SingleSystemMeasurement{R,O}
    result::R
    operands::O
    evidence::Base.RefValue{Union{Nothing,NamedTuple}}
    evidence_lock::ReentrantLock
end

function SingleSystemMeasurement(result, operands)
    return SingleSystemMeasurement(result, operands, Ref{Union{Nothing,NamedTuple}}(nothing),
                                   ReentrantLock())
end

const measurement_formal_properties = (:map, :gram, :reduced_gram, :projection_law, :complement_law)

function measurement_evidence(measurement::SingleSystemMeasurement)
    return lock(getfield(measurement, :evidence_lock)) do
        evidence = getfield(measurement, :evidence)
        if evidence[] === nothing
            evidence[] = single_measurement_details(getfield(measurement, :result),
                                                    getfield(measurement, :operands)...)
        end
        return evidence[]
    end
end

function Base.getproperty(measurement::SingleSystemMeasurement, name::Symbol)
    if name in measurement_formal_properties || name in (:scalar, :relations)
        return getproperty(measurement_evidence(measurement), name)
    end
    return getproperty(getfield(measurement, :result), name)
end

Base.propertynames(measurement::SingleSystemMeasurement, private::Bool=false) =
    (keys(getfield(measurement, :result))..., measurement_formal_properties...)
Base.keys(measurement::SingleSystemMeasurement) = propertynames(measurement)
Base.getindex(measurement::SingleSystemMeasurement, name::Symbol) = getproperty(measurement, name)
Base.NamedTuple(measurement::SingleSystemMeasurement) = measurement_evidence(measurement)
Base.show(io::IO, measurement::SingleSystemMeasurement) = show(io, getfield(measurement, :result))
Base.show(io::IO, mime::MIME"text/plain", measurement::SingleSystemMeasurement) =
    show(io, mime, getfield(measurement, :result))

"""
    measurement(state, evolution, projector[, relations])

Measure a normalized ket after unitary evolution with an orthogonal projection.
Return both outcome probabilities and their projected kets at their original scales.
For a single system, inspecting the formal map, scalar, relations, or projection
laws realizes the evidence on demand. Converting the result to a `NamedTuple`
also realizes that evidence.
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
           SingleSystemMeasurement(result, (state, evolution, projector, other))
end
