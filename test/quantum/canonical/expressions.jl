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
    @test interpret_map(left) == interpret_map(right)
    @test ket_vector(left) == ket_vector(right)
    @test ket_vector(left) == evaluate(ψ, interpret(adjoint(φ) * χ))
    @test ket_vector(left) == interpret(adjoint(φ) * χ) * ket_vector(ψ)
    @test evaluate(ψ, 2) == 2 * ket_vector(ψ)
    @test evaluate(ψ, 0) == zero(H)

    different = InnerProductSpace(VectorSpace(:K, F), :standard;
                                  properties=(FiniteDimensional(F, 2),))
    @test_throws DimensionMismatch interpret(operator(:other, different) * ψ)
    @test_throws DimensionMismatch interpret(adjoint(ket(:other, different)) * ψ)
end

@testset "The scalar field and system keep distinct roles at H = ℂ" begin
    H = ComplexField()
    ψ = ket(:shared_name, H)
    b = bra(:shared_name, H)
    A = operator(:shared_name, H)
    @test quantum_role(ψ) === :ket
    @test quantum_role(b) === :bra
    @test quantum_role(A) === :operator
    @test interpret_map(ψ).space != interpret_map(b).space
    @test interpret_map(ψ).space != interpret_map(A).space

    overlap = b * ψ
    outer = ψ * b
    @test quantum_role(overlap) === :scalar
    @test quantum_role(outer) === :operator
    @test domain(interpret_map(overlap)) == codomain(interpret_map(overlap)) == H
    @test domain(interpret_map(outer)) == codomain(interpret_map(outer)) == H
    @test !(interpret(overlap) isa Map)
    @test interpret(outer) isa Map
    @test_throws DimensionMismatch interpret(ψ * ψ)
    @test_throws DimensionMismatch interpret(b * b)
    @test_throws DimensionMismatch interpret(A * b)
    @test_throws DimensionMismatch interpret(ψ * A * b)
    @test_throws DimensionMismatch interpret(ψ + b)
end
