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
    @test only(ψ.arguments) isa Map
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
    @test (adjoint(A * B) * C).arguments == (adjoint(A * B), C)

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
    separate = operator(:other, different) * ψ
    cross = adjoint(ket(:other, different)) * ψ
    @test domain(interpret(separate)) == different
    @test codomain(interpret(separate)) == indexed_tensor(H => H, different => different)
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
