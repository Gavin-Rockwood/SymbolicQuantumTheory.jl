import LinearAlgebra

@testset "Mixed-state statistics" begin
    @algebra StatisticsQubit HilbertSpace(:statistics_qubit; dimension=2) begin
        @hermitian X Z
        @basis state(n ∈ 0:1) begin
            @action X => state(1 - n)
            @eigen Z => 1 - 2 * n
        end
    end
    a, b = StatisticsQubit(:a), StatisticsQubit(:b)
    u, v = a.state(0) * b.state(0), a.state(1) * b.state(1)
    ρ = density(((1 + im) // 2) * (u + v))
    mixture = (1//2) * (density(u) + density(v))
    marginal = ptrace(ρ, b)
    @test purity(mixture; max_terms=0) == simplify(tr(mixture * mixture); max_terms=0)
    @test purity(ρ) == 1
    @test purity(mixture) == purity(marginal) == 1//2
    @test entropy(ρ) == 0
    @test entropy(mixture) ≈ 1
    @test entropy(marginal) ≈ 1
    @test purity(simplify(marginal)) == 1//2
    @test entropy(simplify(marginal)) ≈ 1
    @test entropy(marginal; base=ℯ) ≈ log(2)
    @test entropy(mixture; basis=(a.state, b.state)) ≈ 1
    @test entropy(ρ; basis=(a.state, b.state)) ≈ 0 atol=1e-12
    matrix = operator_matrix(mixture, (a.state, b.state))
    @test purity(mixture) == LinearAlgebra.tr(matrix^2)
    @test_throws ArgumentError entropy(density(a.state(0)) - density(a.state(1)); basis=a.state)
    @test_throws ArgumentError entropy((3//2) * density(a.state(0)) - (1//2) * density(a.state(1)); basis=a.state)
    @test_throws ArgumentError entropy(2 * a.X; basis=a.state)
    @test_throws ArgumentError entropy(a.state(0) * a.state(1)'; basis=a.state)
    @test_throws ArgumentError entropy(marginal; base=1)
    @test_throws DimensionMismatch entropy(ρ; basis=a.state)
    @test_throws ArgumentError entropy(mixture; basis=(a.state, b.state), max_terms=15)
    @test_throws ArgumentError entropy(a.X)
    plus = ((1 + im) // 2) * (a.state(0) + a.state(1))
    nonorthogonal = (density(a.state(0)) + density(plus)) * (1//2)
    λ = (1 + inv(sqrt(2))) / 2
    @test purity(nonorthogonal) == 3//4
    @test entropy(nonorthogonal; basis=a.state) ≈ -λ*log2(λ) - (1-λ)*log2(1-λ)
    @test_throws DimensionMismatch entropy(marginal; basis=(a.state, b.state))
    @test operator_matrix(spectral_function(exp, a.Z, a.state), a.state) ≈
          [exp(1) 0; 0 exp(-1)]
    @test operator_matrix(spectral_function(x -> exp(im * x), a.X, a.state), a.state) ≈
          [cos(1) im*sin(1); im*sin(1) cos(1)]
    @test operator_matrix(spectral_function(zero, a.Z, a.state), a.state) == zeros(2, 2)
    @test_throws ArgumentError spectral_function(x -> Inf, a.Z, a.state)
end

@testset "Purity trace precedence" begin
    @algebra StatisticsTrace HilbertSpace(:statistics_trace; dimension=2) begin
        @hermitian R U
        @trace R * R = 3//5
    end
    a = StatisticsTrace(:trace)
    @test purity(a.R) == purity(a.R; max_terms=0) == 3//5
    @test purity(a.U; max_terms=0) isa SymbolicQuantumTheory.HeldTrace
    scoped = extend(Relations(), Equation(tr(a.U * a.U), 2//3))
    @test purity(a.U; relations=scoped, max_terms=0) == 2//3
end
