using Symbolics: @variables

@testset "The complete symbolic measurement path" begin
    C = ComplexField()
    H = InnerProductSpace(VectorSpace(:H, C), :standard; complete=true)
    ψ = ket(:ψ, H; properties=(Normalized(),))
    U = operator(:U, H; properties=(Unitary(),))
    P = operator(:P, H; properties=(OrthogonalProjection(),))
    result = measurement(ψ, U, P)

    expected = (adjoint(ψ), adjoint(U), P, U, ψ)
    @test result.expression.arguments == expected
    @test (adjoint(ψ) * adjoint(U)) * (P * (U * ψ)) == result.expression
    @test quantum_role(result.expression) === :scalar
    @test :map in propertynames(result)
    @test keys(result) == propertynames(result)
    @test result[:probability] == result.probability
    @test occursin("probability", repr(MIME"text/plain"(), result))
    @test domain(result.map) == codomain(result.map) == C
    @test NamedTuple(result).map === result.map
    steps = reverse(map(generate_map, expected))
    @test map(domain, steps) == (C, H, H, H, H)
    @test map(codomain, steps) == (H, H, H, H, C)
    @test result.scalar == evaluate(result.map, 1, result.relations)
    @test result.squared_norm == result.probability
    @test result.raw_squared_norm == squared_norm(result.projected, result.relations)
    projector = generate_map(P)
    @test simplify_operator(adjoint(projector) ∘ projector) == projector
    @test result.projection_law == Equation(adjoint(projector) ∘ projector, projector)
    law = result.projection_law
    evolved = generate_map(U) ∘ generate_map(ψ)
    @test result.gram == adjoint(evolved) ∘ (law.left ∘ evolved)
    @test result.reduced_gram == adjoint(evolved) ∘ (law.right ∘ evolved)
    @test result.gram != result.reduced_gram
    @test first(substitute(result.gram, law.left, law.right, Relations())) === result.gram
    @test first(substitute(result.gram, law.left, law.right, result.relations)) == result.reduced_gram
    @test condition_status(Assumption(result.raw_squared_norm, EqualTo(result.probability)),
                           result.relations) === Established
    @test result.complement == addition(C)(1, -result.probability)
    @test result.complementary_squared_norm == result.complement
    @test satisfies(result.probability, Nonnegative(), result.relations)
    @test satisfies(result.probability, AtMost(1), result.relations)
    @test satisfies(result.complement, Nonnegative(), result.relations)
    @test !satisfies(generate_map(result.projected), Normalized())

    I_H = operator(identitymap(H))
    O_H = operator(zero(End(H)))
    @test measurement(ψ, U, I_H).probability == 1
    @test measurement(ψ, U, O_H).probability == 0
    complementary = measurement(ψ, U, I_H - P)
    @test complementary.probability == result.complement == result.complementary_squared_norm
    @test complementary.squared_norm == result.complementary_squared_norm

    @variables θ
    phased = unit_phase(θ) * ψ
    @test phased != ψ
    @test phased + ψ != ψ + ψ
    @test measurement(phased, U, P).probability == result.probability
    @test measurement(im * ψ, U, P).probability == result.probability
    @test_throws ArgumentError unit_phase(im)
    unknown_angle = Point(Space(:Parameter), :θ)
    phase_condition = Assumption(unknown_angle, Membership(RealField()))
    pending_phase = unit_phase(unknown_angle)
    @test phase_condition in domain_conditions(pending_phase)
    @test_throws ArgumentError measurement(pending_phase * ψ, U, P)
    phase_scope = extend(Relations(), phase_condition)
    @test measurement(pending_phase * ψ, U, P, phase_scope).probability == result.probability

    undecided = ket(:unverified, H)
    @test_throws ArgumentError measurement(undecided, U, P)
    @test_throws ArgumentError measurement(ψ, operator(:unverified, H), P)
    @test_throws ArgumentError measurement(ψ, U, operator(:unverified, H))
    scoped = extend(Relations(), Assumption(generate_map(undecided), Isometry()))
    local_result = measurement(undecided, U, P, scoped)
    @test local_result.squared_norm == local_result.probability
    @test !satisfies(generate_map(undecided), Normalized())
end

@testset "Concrete projection preserves the retained norm" begin
    C = ComplexField()
    H = InnerProductSpace(VectorSpace(:Qubit, C), :standard;
                          properties=(FiniteDimensional(C, 2),))
    e₁, e₂ = basis_vector(H, 1), basis_vector(H, 2)
    @test_throws ArgumentError ket((1 // 2) * e₁; properties=(Normalized(),))
    ψ = ket((3 // 5) * e₁ + (4 // 5) * e₂; properties=(Normalized(),))
    basis_ket = ket(e₁)
    P = basis_ket * adjoint(basis_ket)
    U = operator(identitymap(H))
    result = measurement(ψ, U, P)

    @test result.scalar == 9 // 25
    @test result.probability == 9 // 25
    @test result.squared_norm == 9 // 25
    @test result.complement == result.complementary_squared_norm == 16 // 25
    law = result.projection_law
    @test result.gram != result.reduced_gram
    @test first(substitute(result.gram, law.left, law.right, result.relations)) == result.reduced_gram
    @test measurement(ψ, U, U - P).squared_norm == result.complementary_squared_norm
    @test ket_vector(result.projected) == (3 // 5) * e₁
    @test !satisfies(generate_map(result.projected), Normalized())
    @test measurement(im * ψ, U, P).probability == 9 // 25

    half = (1 // 2) * U
    @test squared_norm(ψ) == simplify(ψ' * ψ) == 1
    @test expectation(ψ, half) == simplify(ψ' * half * ψ) == 1 // 2
    @test expectation(ψ, U, half) == simplify(ψ' * U' * half * U * ψ) == 1 // 2
    @test squared_norm(half * U * ψ) == simplify((half * U * ψ)' * (half * U * ψ)) == 1 // 4
    @test_throws ArgumentError measurement(ψ, U, half)
end
