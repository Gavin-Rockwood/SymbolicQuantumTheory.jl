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

function unit_modulus(value, relations)
    all(condition -> condition_status(condition, relations) === Established,
        domain_requirements(value)) || return false
    if value isa Number && is_concrete_scalar(value)
        return isone(abs2(value))
    end
    return condition_status(Assumption(value, UnitModulus()), relations) === Established
end

function phase_free_ket(map::Map, relations)
    isequal(domain(map), ComplexField()) || return map
    isempty(domain_conditions(map, relations)) || return map
    if map.method === (*)
        coefficient, operand, _ = scale_components(map)
        unit_modulus(coefficient, relations) && return phase_free_ket(operand, relations)
    elseif map.method === (∘)
        outer, inner = map.arguments
        islinear(outer, ComplexField(), relations) || return map
        reduced = phase_free_ket(inner, relations)
        reduced === inner || return outer ∘ reduced
    end
    return map
end

function measurement_pairing(map::Map)
    norms = selected_norms(map)
    norms === nothing && return pairing_data(codomain(map))
    return norms[2]
end

function measurement_ket(q, relations)
    map = interpret_map(q, relations)
    canonical_role(map.space) isa KetRole || throw(ArgumentError("expected a canonical ket"))
    return map
end

function measurement_chain(state, evolution, effect, relations)
    ket_map = measurement_ket(state, relations)
    H = codomain(ket_map)
    U, A = interpret_map(evolution, relations), interpret_map(effect, relations)
    for map in (U, A)
        canonical_role(map.space) isa OperatorRole ||
            throw(ArgumentError("evolution and measurement require canonical operators"))
        isequal(domain(map), H) && isequal(codomain(map), H) ||
            throw(DimensionMismatch("measurement operators must act on the ket's Hilbert space"))
    end
    expression = adjoint(state) * adjoint(evolution) * effect * evolution * state
    return expression, interpret_map(expression, relations), ket_map, U, A
end

function scalar_product(left, right, relations)
    return evaluate(multiplication(ComplexField()), (left, right), relations)
end

function identity_coefficient(map::Map, relations)
    isempty(domain_conditions(map, relations)) || return nothing
    is_identity_chain(map) && return 1
    map.method === zero && return 0
    if map.method === (*)
        coefficient, operand, _ = scale_components(map)
        inner = identity_coefficient(operand, relations)
        inner === nothing || return scalar_product(coefficient, inner, relations)
    end
    return nothing
end

# For an explicit chain, apply the actual factors from right to left when
# their own requirements are established. Retain a guarded application otherwise.
function measurement_action(map::Map, value, relations)
    isempty(domain_conditions(map, relations)) && belongs(value, domain(map), relations) ||
        return evaluate(map, value, relations)
    return foldr((factor, input) -> evaluate(factor, input, relations),
                 composition_factors(map); init=value)
end

function identity_weights(map, relations)
    ordered = composition_factors(map)
    length(ordered) > 1 && all(factor -> islinear(factor, ComplexField(), relations), ordered) ||
        return nothing
    coefficient = 1
    remaining = Map[]
    for factor in @view ordered[1:end-1]
        weight = isequal(domain(factor), codomain(factor)) ? identity_coefficient(factor, relations) :
                 nothing
        if weight === nothing
            push!(remaining, factor)
        else
            coefficient = scalar_product(coefficient, weight, relations)
        end
    end
    length(remaining) == length(ordered) - 1 && return nothing
    push!(remaining, last(ordered))
    return coefficient, foldl(∘, remaining)
end

function ket_norm_squared(map::Map, pairing, relations)
    map = phase_free_ket(map, relations)
    H = codomain(map)
    if isempty(domain_conditions(map, relations))
        standard = pairing_data(ComplexField())
        if permitted(map, Isometry(standard, pairing), relations)
            gram = adjoint(map, standard, pairing; relations) ∘ map
            return evaluate(simplify_operator(gram, relations), 1, relations)
        end
        if map.method === zero
            return zero(ComplexField())
        elseif map.method === (*)
            coefficient, operand, _ = scale_components(map)
            norm = ket_norm_squared(operand, pairing, relations)
            magnitude = scalar_product(conjugated_scalar(coefficient, relations), coefficient, relations)
            return scalar_product(magnitude, norm, relations)
        elseif map.method === (∘)
            weighted = identity_weights(map, relations)
            if weighted !== nothing
                coefficient, operand = weighted
                magnitude = scalar_product(conjugated_scalar(coefficient, relations), coefficient,
                                           relations)
                return scalar_product(magnitude, ket_norm_squared(operand, pairing, relations),
                                      relations)
            end
        end
    end
    value = measurement_action(map, 1, relations)
    return evaluate(inner_product(H, pairing), (value, value), relations)
end

"""The squared norm of the original, possibly unnormalized, ket."""
function squared_norm(state, relations::Relations=Relations())
    map = measurement_ket(state, relations)
    return ket_norm_squared(map, measurement_pairing(map), relations)
end

function measurement_expectation(state, effect, pairing, relations)
    isempty(domain_conditions(state, relations)) && isempty(domain_conditions(effect, relations)) ||
        return nothing
    reduced = phase_free_ket(state, relations)
    coefficient = identity_coefficient(effect, relations)
    if coefficient !== nothing
        return scalar_product(coefficient, ket_norm_squared(reduced, pairing, relations), relations)
    end
    subtracted = complement_operand(effect)
    if subtracted !== nothing
        probability = measurement_expectation(reduced, subtracted, pairing, relations)
        probability === nothing || return subtract_scalar(ket_norm_squared(reduced, pairing, relations),
                                                           probability, relations)
    end
    value = measurement_action(reduced, 1, relations)
    acted = measurement_action(effect, value, relations)
    return evaluate(inner_product(codomain(state), pairing), (value, acted), relations)
end

subtract_scalar(left, right, relations) =
    evaluate(addition(ComplexField()), (left, vector_negative(ComplexField(), right)), relations)

function complement_operand(map)
    map.method === (+) || return nothing
    left, right = map.arguments
    is_identity_chain(left) && right.method === (-) && return only(right.arguments)
    is_identity_chain(right) && left.method === (-) && return only(left.arguments)
    return nothing
end

function complement_scope(complement, projector, pairing, relations)
    law = projection_law(projector, pairing, relations)
    # (I - P)† = I - P and (I - P)^2 = I - 2P + P^2 = I - P.
    return extend(relations, law, Assumption(complement, SelfAdjoint(pairing)),
                  Assumption(complement, Idempotent()))
end

function orthogonal_projection_scope(projector, pairing, relations)
    permitted(projector, OrthogonalProjection(pairing, pairing), relations) && return relations
    operand = complement_operand(projector)
    operand === nothing && throw(ArgumentError("measurement requires an orthogonal projection"))
    evidence = orthogonal_projection_scope(operand, pairing, relations)
    return complement_scope(projector, operand, pairing, evidence)
end

"""
    expectation(state, evolution, effect[, relations])

Evaluate the five-factor expectation at the tensor unit. No projection or
normalization is assumed about the effect and state.
"""
function expectation(state, evolution, effect, relations::Relations=Relations())
    _, chain, ket_map, U, A = measurement_chain(state, evolution, effect, relations)
    raw = evaluate(chain, 1, relations)
    isempty(domain_conditions(chain, relations)) || return raw
    value = measurement_expectation(U ∘ ket_map, A, measurement_pairing(ket_map), relations)
    return value === nothing ? raw : value
end

function projection_law(projector, pairing, relations)
    dagger = adjoint(projector, pairing, pairing; relations)
    self = simplify_operator(dagger, relations)
    isequal(self, projector) || throw(ArgumentError("a measurement requires self-adjointness"))
    reduced = simplify_operator(self ∘ projector, relations)
    isequal(reduced, projector) || throw(ArgumentError("a measurement requires idempotence"))
    return Equation(dagger ∘ projector, projector)
end

function derive_projected_norm(evolved, law, pairing, relations)
    evolved_adjoint = adjoint(evolved, pairing_data(ComplexField()), pairing; relations)
    gram = evolved_adjoint ∘ (law.left ∘ evolved)
    expected = evolved_adjoint ∘ (law.right ∘ evolved)
    reduced, scope = substitute(gram, law.left, law.right, extend(relations, law))
    isequal(reduced, expected) || throw(ArgumentError("could not reduce the projected Gram map"))
    # Move the outer adjoint through the pairing at one, then evaluate the
    # reduced middle map on the evolved vector.
    norm = measurement_expectation(evolved, law.right, pairing, scope)
    norm === nothing && throw(ArgumentError("projected norm requirements are unresolved"))
    return (; gram, reduced, norm, relations=scope)
end

function verify_concrete_agreement(left, right)
    left isa Number && right isa Number && is_concrete_scalar(left) && is_concrete_scalar(right) ||
        return nothing
    (left == right || isapprox(left, right)) ||
        throw(ArgumentError("concrete expectation and projected norm disagree"))
    return nothing
end

function verify_outcome_agreement(left, right)
    isequal(left, right) && return nothing
    if left isa Number && right isa Number && is_concrete_scalar(left) && is_concrete_scalar(right)
        return verify_concrete_agreement(left, right)
    end
    throw(ArgumentError("the reduced Gram map does not give the symbolic outcome"))
end

function verify_concrete_probability(value)
    value isa Number && is_concrete_scalar(value) || return nothing
    iszero(imag(value)) && zero(real(value)) <= real(value) <= one(real(value)) ||
        throw(ArgumentError("a concrete measurement probability must lie between zero and one"))
    return nothing
end

"""
    measurement(state, evolution, projector[, relations])

Build the ordered measurement chain and derive the two outcome probabilities
using a normalized ket, unitary evolution, and an orthogonal projection. The
projected ket retains its original scale.
"""
function measurement(state, evolution, projector, relations::Relations=Relations())
    expression, chain, ket_map, U, P = measurement_chain(state, evolution, projector, relations)
    isempty(domain_conditions(chain, relations)) ||
        throw(ArgumentError("measurement domain conditions are unresolved"))
    H = codomain(ket_map)
    pairing = measurement_pairing(ket_map)
    standard = pairing_data(ComplexField())
    normalized = phase_free_ket(ket_map, relations)
    permitted(normalized, Isometry(standard, pairing), relations) ||
        throw(ArgumentError("measurement requires a normalized input ket"))
    permitted(U, Unitary(pairing, pairing), relations) ||
        throw(ArgumentError("measurement requires unitary evolution"))
    scoped = orthogonal_projection_scope(P, pairing, relations)

    law = projection_law(P, pairing, scoped)
    evolved = evolution * state
    projected = projector * evolved
    evolved_map = U ∘ ket_map
    yes = derive_projected_norm(evolved_map, law, pairing, scoped)
    scoped = yes.relations
    raw_norm = squared_norm(projected, scoped)
    scalar = evaluate(chain, 1, scoped)
    probability = measurement_expectation(evolved_map, P, pairing, scoped)
    complement = subtract_scalar(1, probability, scoped)

    Q = identitymap(H) - P
    scoped = complement_scope(Q, P, pairing, scoped)
    complement_law = projection_law(Q, pairing, scoped)
    no = derive_projected_norm(evolved_map, complement_law, pairing, scoped)
    verify_concrete_agreement(probability, scalar)
    verify_concrete_agreement(probability, raw_norm)
    verify_outcome_agreement(probability, yes.norm)
    verify_outcome_agreement(complement, no.norm)
    verify_concrete_probability(probability)
    verify_concrete_probability(complement)
    scoped = extend(no.relations, Assumption(probability, Nonnegative()),
                    Assumption(complement, Nonnegative()), Assumption(probability, AtMost(1)),
                    Assumption(complement, AtMost(1)))
    if comparable(raw_norm, probability)
        scoped = extend(scoped, Equation(raw_norm, probability))
    end
    if comparable(scalar, probability)
        scoped = extend(scoped, Equation(scalar, probability))
    end
    return (; expression, map=chain, scalar, probability, projected, gram=yes.gram,
            reduced_gram=yes.reduced, complementary_squared_norm=no.norm,
            raw_squared_norm=raw_norm,
            squared_norm=yes.norm, complement, projection_law=law, complement_law, relations=scoped)
end
