@testset "Joint expectation and Bell state measurement" begin
    @algebra MeasurementQubit begin
        @unitary X
        @operator Z
        @basis state(n ∈ 0:1) begin
            @action X => state(1 - n)
            @eigen Z => 1 - 2 * n
        end
    end

    q1, q2, q3 = MeasurementQubit(:left), MeasurementQubit(:right), MeasurementQubit(:other)
    left₀, left₁ = q1.state(0), q1.state(1)
    right₀, right₁ = q2.state(0), q2.state(1)
    a, b = left₀ * right₀, left₁ * right₁
    I₁, I₂ = operator(identitymap(q1.space)), operator(identitymap(q2.space))
    U = I₁ * I₂
    P = left₀ * left₀'
    Q = I₁ - P
    amplitude = 1 // 2 + (1 // 2) * im
    ψ = amplitude * (a + b)
    reversed = amplitude * (right₀ * left₀ + right₁ * left₁)
    Z₁, Z₂ = q1.Z, q2.Z
    X₁, X₂ = q1.X, q2.X
    coupled = Z₁ * Z₂

    @test squared_norm(ψ) === simplify(ψ' * ψ) === 1
    @test expectation(ψ, Z₁) === simplify(ψ' * Z₁ * ψ) === 0
    @test expectation(ψ, coupled) === simplify(ψ' * coupled * ψ) === 1
    @test expectation(ψ, U, coupled) == simplify(ψ' * U' * coupled * U * ψ) == 1
    @test expectation(ψ, X₁, coupled) === simplify(ψ' * X₁' * coupled * X₁ * ψ) === -1
    @test simplify(ψ' * X₁' * coupled * X₁ * ψ, q1) === -1

    result = measurement(ψ, U, P)
    @test result.expression == ψ' * U' * P * U * ψ
    @test result.probability === expectation(ψ, U, P) === 1 // 2
    @test result.complement == expectation(ψ, U, Q) == 1 // 2
    @test result.probability == result.squared_norm == result.raw_squared_norm ==
          squared_norm(result.projected, result.relations)
    @test result.complement == result.complementary_squared_norm ==
          squared_norm(result.complementary_projected, result.relations)
    @test simplify(result.projected) == amplitude * a
    @test simplify(result.complementary_projected) == amplitude * b
    @test !hasproperty(result, :map)

    for (state, coefficient) in ((reversed, amplitude), (im * ψ, im * amplitude))
        alternative = measurement(state, U, P)
        @test alternative.probability == result.probability
        @test simplify(alternative.projected) == coefficient * a
    end

    @test expectation(2 * ψ, coupled) == simplify((2 * ψ)' * coupled * (2 * ψ)) == 4
    @test_throws DimensionMismatch expectation(ψ, q3.Z)
    @test_throws DimensionMismatch expectation(ψ, q3.X, P)
    @test_throws DimensionMismatch expectation(X₁ * right₀, P)
    @test_throws ArgumentError expectation(X₁, P)
    @test_throws ArgumentError measurement(a + b, U, P)
    @test_throws ArgumentError measurement(ψ, operator(:unknown, q1.space), P)
    @test_throws ArgumentError measurement(ψ, U, I₁ / 2)

    asymmetric = (3 // 5) * a + (4 // 5) * b
    evolution = X₂ * X₁
    evolved = measurement(asymmetric, evolution, P)
    @test evolved.probability == simplify(asymmetric' * evolution' * P * evolution * asymmetric) ==
          16 // 25
    @test evolved.complement == 9 // 25
    @test simplify(evolved.projected) == (4 // 5) * a
end

@testset "Symbolic joint measurement without an algebra" begin
    H = HilbertSpace(:symbolic_measurement_left)
    K = HilbertSpace(:symbolic_measurement_right)
    left = ket(:left, H; properties=(Normalized(),))
    right = ket(:right, K; properties=(Normalized(),))
    ψ = left * right
    U = operator(:U, H; properties=(Unitary(),))
    P = operator(:P, H; properties=(OrthogonalProjection(),))
    result = measurement(ψ, U, P)

    @test squared_norm(ψ) == simplify(ψ' * ψ) == 1
    @test result.probability isa Point
    @test result.probability == expectation(ψ, U, P) == simplify(ψ' * U' * P * U * ψ)
    @test result.raw_squared_norm == result.probability
    @test !hasproperty(result, :map)
end
