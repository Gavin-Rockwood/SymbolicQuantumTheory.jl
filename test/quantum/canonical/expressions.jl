using Symbolics: @variables

@testset "Concrete scalar result types" begin
    @test QExpr(2) === QExpr{CanonicalQuantumMechanics}(2)
    zero_phase = QExpr((0 // 1) * im)
    @test simplify(zero_phase) === interpret(zero_phase) === evaluate(zero_phase, 1) === 0
    @test simplify(QExpr((1 // 2) + (0 // 1) * im)) === 1 // 2
    @test interpret(QExpr(ComplexF32(2, -0.0f0))) === 2.0f0
    tiny_phase = ComplexF32(2, nextfloat(0.0f0))
    @test simplify(QExpr(tiny_phase)) === interpret(QExpr(tiny_phase)) === tiny_phase
    exact_phase = (1 // 2) + (1 // 3) * im
    @test simplify(QExpr(exact_phase)) === exact_phase

    H = HilbertSpace(:scalar_result_left; dimension=2)
    K = HilbertSpace(:scalar_result_right; dimension=2)
    state = ((1 // 2) + (1 // 2) * im) * ket(basis_vector(H, 1)) * ket(basis_vector(K, 1))
    overlap = state' * state
    @test simplify(overlap) === interpret(overlap) === evaluate(overlap, 1) === 1 // 2
end

@testset "Flat quantum expressions and ordered role paths" begin
    F = ComplexField()
    H = InnerProductSpace(VectorSpace(:H, F), :standard;
                          properties=(FiniteDimensional(F, 2),))
    ψ, φ, χ = (ket(name, H) for name in (:ψ, :φ, :χ))
    A, B, C = (operator(name, H) for name in (:A, :B, :C))
    T = QExpr{CanonicalQuantumMechanics}
    @test ψ isa T
    @test ψ.method === identity
    @test quantum_role(ψ) === :ket
    realized_ψ = generate_map(ψ)
    @test ket_vector(ψ) == evaluate(realized_ψ, 1)
    @test isequal(ψ, ket(:ψ, H))
    @test hash(ψ) == hash(ket(:ψ, H))
    @test (A * B) isa T
    @test adjoint(φ) isa T
    @test adjoint(φ).method === adjoint
    @test adjoint(φ).arguments == (φ,)
    @test (A + B) isa T

    @test (A * (B * C)).method === (*)
    @test ((A * B) * C).arguments == (A, B, C)
    @test (A * (B * C)).arguments == (A, B, C)
    @test (A * (B * C)) == ((A * B) * C)
    @test A * B != B * A
    @test (A + (B + C)).method === (+)
    @test ((A + B) + C).arguments == (A, B, C)
    @test (A + (B + C)).arguments == (A, B, C)
    @test (A + (B + C)) == ((A + B) + C)
    @test (A * (B + C)).arguments == (A, B + C)
    held_product = adjoint(A * B; auto=false)
    @test (held_product * C).arguments == (held_product, C)

    left = (ψ * adjoint(φ)) * χ
    right = ψ * (adjoint(φ) * χ)
    @test left == right
    @test hash(left) == hash(right)
    @test left.arguments == right.arguments == (ψ, adjoint(φ), χ)
    @test quantum_role(left) === :ket
    @test quantum_role(right) === :ket
    @test quantum_role(adjoint(φ) * χ) === :scalar
    @test quantum_role(ψ * adjoint(φ)) === :operator
    @test generate_map(left) == generate_map(right)
    @test ket_vector(left) == ket_vector(right)
    @test ket_vector(left) == evaluate(ψ, interpret(adjoint(φ) * χ))
    @test ket_vector(left) == interpret(adjoint(φ) * χ) * ket_vector(ψ)
    @test evaluate(ψ, 2) == 2 * ket_vector(ψ)
    @test evaluate(ψ, 0) == zero(H)

    different = InnerProductSpace(VectorSpace(:K, F), :standard;
                                  properties=(FiniteDimensional(F, 2),))
    @test_throws DimensionMismatch operator(:other, different) * ψ
    cross = adjoint(ket(:other, different)) * ψ
    @test domain(interpret(cross)) == different
    @test codomain(interpret(cross)) == H
end

@testset "The scalar field and system keep distinct roles at H = ℂ" begin
    H = ComplexField()
    ψ = ket(:shared_name, H)
    b = bra(:shared_name, H)
    A = operator(:shared_name, H)
    @test quantum_role(ψ) === :ket
    @test quantum_role(b) === :bra
    @test quantum_role(A) === :operator
    @test generate_map(ψ).space != generate_map(b).space
    @test generate_map(ψ).space != generate_map(A).space

    overlap = b * ψ
    outer = ψ * b
    @test quantum_role(overlap) === :scalar
    @test quantum_role(outer) === :operator
    @test domain(generate_map(overlap)) == codomain(generate_map(overlap)) == H
    @test domain(generate_map(outer)) == codomain(generate_map(outer)) == H
    @test !(interpret(overlap) isa Map)
    @test interpret(outer) isa Map
    @test_throws DimensionMismatch interpret(ψ * ψ)
    @test_throws DimensionMismatch interpret(b * b)
    @test_throws DimensionMismatch interpret(A * b)
    @test_throws DimensionMismatch interpret(ψ * A * b)
    @test_throws DimensionMismatch interpret(ψ + b)
end

@testset "Canonical names, signatures and explicit realization" begin
    @algebra AtomSemantics HilbertSpace(:atom_semantics; dimension=3) begin
        @operator R(α) :unitary
        @hermitian N
        @basis fock(n ∈ 0:2) begin
            @eigen N => n
        end
    end

    site = AtomSemantics(:atom_site)
    state = site.fock(2)
    @test isequal(state, AtomSemantics(:atom_site).fock(2))
    @test hash(state) == hash(AtomSemantics(:atom_site).fock(2))
    @test state != site.fock(1)
    @test state != AtomSemantics(:other_site).fock(2)
    @test simplify(state' * site.N^2 * state) == 4
    @test simplify(state' * site.fock(1)) == 0
    @test satisfies(site.R(1 // 2), Unitary())
    @test site.R(1 // 2) != site.R(1 // 3)
    rotation = site.R(1 // 2)
    @test generate_map(rotation) == interpret(rotation)
    for (expr, roundtrip) in ((state, QExpr(generate_map(state))),
                              (rotation, operator(generate_map(rotation))))
        @test isequal(expr, roundtrip)
        @test hash(expr) == hash(roundtrip)
        @test Dict(expr => :retained)[roundtrip] === :retained
        @test quantum_role(expr) === quantum_role(roundtrip)
    end
    @test rotation != operator(generate_map(AtomSemantics(:other_site).R(1 // 2)))

    D = dense_domain(site.space, VectorSpace(:atom_semantics_dense, ComplexField()))
    original = Map(:restricted_atom, Hom(D, site.space))
    imported = operator(original)
    realized_import = generate_map(imported)
    @test operator(realized_import) == imported
    @test domain(realized_import) == D
    @test codomain(realized_import) == site.space
    @test domain(imported) == codomain(imported) == Set((site.space,))
    guarded = imported * state
    @test !isempty(domain_conditions(guarded))
    @test Set(domain_conditions(simplify(guarded))) == Set(domain_conditions(guarded))
    realized_state = ket_vector(state)
    explicit_requirements = domain_conditions(evaluate(original, realized_state))
    @test Set(domain_conditions(guarded)) == Set(explicit_requirements)
    allowed = extend(Relations(), explicit_requirements...)
    @test isempty(domain_conditions(guarded, allowed))
    @test isempty(domain_conditions(evaluate(original, realized_state, allowed), allowed))
    requirement = only(explicit_requirements)
    denied = extend(Relations(), Assumption(requirement.subject, Not(requirement.property)))
    @test condition_status(requirement, denied) === Contradicted
    @test_throws ArgumentError domain_conditions(guarded, denied)
    @test_throws ArgumentError simplify(guarded, denied)
    @test_throws ArgumentError evaluate(original, realized_state, denied)

    zero_state = simplify(0 * state)
    @test quantum_role(zero_state) === :ket
    @test domain(zero_state) == domain(state)
    @test codomain(zero_state) == codomain(state)
    @test ket_vector(zero_state) == zero(site.space)

    @variables denominator
    pending = Assumption(denominator, Nonzero())
    weighted = guarded_divide(denominator, denominator) * state
    @test Set(domain_conditions(weighted)) == Set((pending,))
    @test Set(domain_conditions(simplify(weighted))) == Set((pending,))
    facts = Relations(; assumptions=(pending,))
    @test isempty(domain_conditions(weighted, facts))
    @test ket_vector(weighted, facts) == ket_vector(state)
end
