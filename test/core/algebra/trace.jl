using LinearAlgebra: tr

@testset "Core trace in an explicit complete orthonormal basis" begin
    H = InnerProductSpace(VectorSpace(:trace_core, ComplexField());
                          properties=(FiniteDimensional(ComplexField(), 2),))
    other = InnerProductSpace(VectorSpace(:trace_core_other, ComplexField());
                              properties=(FiniteDimensional(ComplexField(), 2),))
    vectors = (Point(H, :trace_e1), Point(H, :trace_e2))
    @test tr(identitymap(ComplexField()), (1,)) == 1
    @test_throws DimensionMismatch tr(Map(:mismatched_trace_map, H, other), vectors)
    @test_throws ArgumentError tr(identitymap(H), (first(vectors),))
    @test_throws ArgumentError tr(identitymap(H), (first(vectors), first(vectors)))
    @test_throws ArgumentError tr(identitymap(H), (first(vectors), sum(vectors)))
    @test_throws ArgumentError tr(identitymap(H), vectors; max_terms=1)
    pairing = inner_product(H)
    orthonormality = Tuple(Equation(evaluate(pairing, (a, b)), i == j ? 1 : 0)
                           for (i, a) in enumerate(vectors)
                           for (j, b) in enumerate(vectors))
    @test_throws ArgumentError tr(identitymap(H), vectors)
    @test tr(identitymap(H), vectors;
             relations=extend(Relations(), orthonormality...)) == 2
end
