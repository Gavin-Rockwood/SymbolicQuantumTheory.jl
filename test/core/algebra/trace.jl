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

@testset "Formal trace of core endomorphisms" begin
    F = RealField()
    V = VectorSpace(:finite_core_trace, F; properties=(FiniteDimensional(F, 2),))
    W = VectorSpace(:unknown_core_trace, F)
    A, B = Map(:A, End(V)), Map(:B, End(W))

    finite = tr(A)
    @test finite isa Point && belongs(finite, F)
    @test isempty(domain_conditions(finite))
    @test finite == tr(A; field=F)
    @test hash(finite) == hash(tr(A))
    @test tr(identitymap(V)) isa Point

    unresolved = tr(B)
    @test unresolved isa Point && belongs(unresolved, F)
    @test any(condition -> condition.property.predicate === :trace_exists,
              domain_conditions(unresolved))
    scoped = extend(Relations(), Assumption(W, FiniteDimensional(F, 3)))
    @test isempty(domain_conditions(tr(B; relations=scoped), scoped))
    contradicted = extend(Relations(), Assumption(B, Not(Property(:trace_exists))))
    @test_throws ArgumentError tr(B; relations=contradicted)

    C = ComplexField()
    infinite_space = VectorSpace(:infinite_core_trace, C; properties=(Property(:infinite_dimensional, C),))
    infinite = tr(identitymap(infinite_space))
    @test infinite isa Point && belongs(infinite, C)
    @test !isempty(domain_conditions(infinite))

    @test_throws DimensionMismatch tr(Map(:different_endpoints, Hom(V, W)))
    @test_throws ArgumentError tr(Map(:not_linear, V, V))
    @test_throws ArgumentError tr(A; field=C)
    @test tr([1 2; 3 4]) == 5
end

@testset "Formal partial trace keeps keyed tensor endpoints" begin
    F = ComplexField()
    V = VectorSpace(:core_trace_v, F; properties=(FiniteDimensional(F, 2),))
    W = VectorSpace(:core_trace_w, F; properties=(FiniteDimensional(F, 3),))
    K = VectorSpace(:core_trace_k, F)
    A = indexed_tensor(:left => Map(:A, End(V)), :middle => Map(:B, End(W)),
                       K => Map(:C, End(K)))

    @test ptrace(A, ()) === A
    @test ptrace(A, (:left, K, :middle)) == tr(A)
    @test isempty(domain_conditions(ptrace(A, :middle)))
    unknown = ptrace(A, K)
    @test any(condition -> condition.property.predicate === :trace_exists,
              domain_conditions(unknown))
    @test unknown == ptrace(A, (K,))
    scope = extend(Relations(), domain_conditions(unknown)...)
    @test isempty(domain_conditions(ptrace(A, K; relations=scope), scope))
    @test ptrace(unknown, (:left, :middle)) == tr(unknown) == tr(A)

    reduced = ptrace(A, (:middle, K))
    @test reduced isa Map && islinear(reduced, F)
    space = indexed_tensor(:left => V)
    @test domain(reduced) == codomain(reduced) == space
    @test tensor_factors(domain(reduced)) == (:left => V,)
    @test reduced == ptrace(A, (K, :middle))
    @test reduced == ptrace(unknown, :middle) == ptrace(ptrace(A, :middle), K)

    known = indexed_tensor(:left => identitymap(V), :middle => identitymap(W))
    @test isempty(domain_conditions(tr(known)))
    @test isempty(domain_conditions(ptrace(known, :middle)))

    @test_throws ArgumentError ptrace(A, (:middle, :middle))
    @test_throws ArgumentError ptrace(A, :absent)
    @test_throws ArgumentError ptrace(A, 1)
    @test_throws ArgumentError ptrace(A, :middle; field=RealField())
    @test_throws ArgumentError ptrace(identitymap(V), :left)
    @test_throws ArgumentError ptrace(identitymap(V ⊗ W), :middle)
    @test_throws DimensionMismatch ptrace(Map(:different_endpoints, Hom(domain(A), space)), ())
end
