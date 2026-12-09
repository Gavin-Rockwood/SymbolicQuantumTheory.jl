module PrescribedSimilarityExample
include("../../examples/perturbative_similarity.jl")
end

@testset "prescribed perturbative similarity transform" begin
    E = PrescribedSimilarityExample
    # Each truncation verifies a separate coefficient of the hand-derived formula.
    for order in 0:3
        p = power_series(E.transformed;parameter=E.y,order)
        expected = sum(E.y^k*E.coefficients[k+1] for k in 0:order)
        @test normalform(p-expected).op === :zero
    end
    slow = SQT._power_series(E.transformed;parameter=E.y,order=3,optimize=false)
    @test normalform(E.polynomial-slow).op === :zero
    inverse = power_series(exp(-E.S)*E.polynomial*exp(E.S);parameter=E.y,order=3)
    @test normalform(inverse-E.H).op === :zero
    @test normalform(E.spin_S+adjoint(E.spin_S)).op === :zero
    @test normalform(E.spin_polynomial-adjoint(E.spin_polynomial)).op === :zero
    @test signature(E.spin_polynomial) == signature(E.spin_H)
    for ratio in E.error_ratios
        @test 14 < ratio < 18
    end
    for t in (-0.02,0.02)
        @test isapprox(E.exact_matrix(t),E.matrix_value(E.spin_polynomial,t);atol=1e-7,rtol=0)
    end
end
