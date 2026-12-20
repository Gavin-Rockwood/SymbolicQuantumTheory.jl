@testset "Duals, Riesz representation and symbolic adjoints" begin
    C = ComplexField()
    H, K = (InnerProductSpace(VectorSpace(name, C), :standard;
                             properties=(FiniteDimensional(C, 2),)) for name in (:H, :K))
    A = Map(:A, BoundedHom(H, K))
    x, y = Point(H, :x), Point(K, :y)

    @test domain(riesz(H)) == H
    @test codomain(riesz(H)) == continuous_dual(H)
    @test riesz(H).signature.conjugate_linear == (1,)
    @test domain(inverse_riesz(H)) == continuous_dual(H)
    @test codomain(inverse_riesz(H)) == H
    bra = riesz(H)(x)
    @test bra isa Map
    @test belongs(bra, algebraic_dual(H))
    @test belongs(bra, continuous_dual(H))
    @test islinear(bra, C)
    @test bra(x) == inner_product(H)(x, x)
    @test riesz(H)(im * x) == -im * bra
    @test inverse_riesz(H)(bra) == x
    functional = Map(:ell, continuous_dual(H))
    @test riesz(H)(inverse_riesz(H)(functional)) == functional

    dagger = adjoint(A)
    @test dagger.method === adjoint
    @test dagger.arguments == (A,)
    @test domain(dagger) == K
    @test codomain(dagger) == H
    @test isbounded(dagger)
    @test islinear(dagger, C)
    expanded = expand_adjoint(dagger)
    @test expanded.method === (∘)
    @test domain(expanded) == K
    @test codomain(expanded) == H
    @test expanded(y) == dagger(y)

    precompose = precomposition(A)
    @test domain(precompose) == continuous_dual(K)
    @test codomain(precompose) == continuous_dual(H)
    @test precompose(riesz(K)(y))(x) == riesz(K)(y)(A(x))

    incomplete = InnerProductSpace(VectorSpace(:incomplete, C), :standard)
    @test codomain(riesz(incomplete)) == continuous_dual(incomplete)
    @test_throws ArgumentError inverse_riesz(incomplete)
    unbounded = Map(:plain, Hom(incomplete, incomplete))
    @test_throws ArgumentError precomposition(unbounded)
    @test domain(precomposition(unbounded; continuous=false)) == algebraic_dual(incomplete)
end

@testset "Guarded adjoint laws and pairing choices" begin
    C = ComplexField()
    H, K, L, M = (InnerProductSpace(VectorSpace(name, C), :standard;
                                   properties=(FiniteDimensional(C, 2),)) for name in (:H, :K, :L, :M))
    A, B, D = Map(:A, BoundedHom(H, K)), Map(:B, BoundedHom(K, L)), Map(:D, BoundedHom(L, M))
    pair = B ∘ A

    @test adjoint(pair).arguments == (pair,)
    @test simplify_operator(adjoint(im * A)) == -im * adjoint(A)
    @test simplify_operator(adjoint(pair)) == adjoint(A) ∘ adjoint(B)
    @test simplify_operator(adjoint(adjoint(A))) == A
    @test simplify_operator(adjoint(identitymap(H))) == identitymap(H)

    left, right = (D ∘ B) ∘ A, D ∘ (B ∘ A)
    expected = adjoint(A) ∘ adjoint(B) ∘ adjoint(D)
    @test simplify_operator(adjoint(left)) == expected
    @test simplify_operator(adjoint(right)) == expected

    standard = InnerProductStructure(C, :standard)
    weighted = InnerProductStructure(C, :weighted)
    V = Space(VectorSpace(:multi_pairing, C), (standard, weighted);
              properties=(FiniteDimensional(C, 2),))
    E = Map(:E, Hom(V, V))
    @test_throws ArgumentError adjoint(E)
    e₁ = adjoint(E, standard, standard)
    @test adjoint(E, inner_product(V, standard), :standard) == e₁
    e₂ = adjoint(E, weighted, standard)
    @test e₁ != e₂
    @test length(Set((e₁, e₂))) == 2
    @test simplify_operator(adjoint(e₂, standard, weighted)) == E
    wrong_double = adjoint(e₂, weighted, standard)
    @test simplify_operator(wrong_double) == wrong_double
end

@testset "Densely defined adjoints keep their own domains" begin
    F = ComplexField()
    H, K = (InnerProductSpace(VectorSpace(name, F), :standard; complete=true) for name in (:H, :K))
    D = dense_domain(H, VectorSpace(:core, F))
    A = Map(:A, Hom(D, K))
    dagger = adjoint(A)
    D_dagger = domain(dagger)
    @test D_dagger != K
    @test codomain(dagger) == H
    @test dagger.method === adjoint

    y = Point(K, :y)
    condition = Assumption(y, Membership(D_dagger))
    application = dagger(y)
    @test application.space == H
    @test condition in domain_conditions(application)
    @test !belongs(y, D_dagger)

    scoped = extend(Relations(), condition)
    @test !(condition in domain_conditions(application, scoped))
    @test condition in domain_conditions(application)
    denied = extend(Relations(), Assumption(y, Not(Membership(D_dagger))))
    @test_throws ArgumentError evaluate(dagger, y, denied)

    B = Map(:B, BoundedHom(K, K))
    restricted_product = adjoint(B ∘ A)
    @test simplify_operator(restricted_product) == restricted_product
    double = adjoint(dagger)
    density = Assumption(D_dagger, DenseIn(K))
    @test density in domain_conditions(double)
    @test simplify_operator(double) == double
    @test simplify_operator(double, extend(Relations(), density)) != A
end

@testset "Intervening pairings must agree for the adjoint product law" begin
    F = ComplexField()
    H = InnerProductSpace(VectorSpace(:H, F), :standard;
                          properties=(FiniteDimensional(F, 2),))
    K = InnerProductSpace(VectorSpace(:K, F), :standard;
                          properties=(FiniteDimensional(F, 2),))
    p = InnerProductStructure(F, :ordinary)
    q = InnerProductStructure(F, :weighted)
    W = Space(VectorSpace(:W, F), (p, q); properties=(FiniteDimensional(F, 2),))

    A = Map(:A, BoundedHom(H, W; target_pairing=p))
    B = Map(:B, BoundedHom(W, K; source_pairing=q))
    expression = adjoint(B ∘ A)
    @test simplify_operator(expression) == expression

    matching = Map(:B, BoundedHom(W, K; source_pairing=p))
    @test simplify_operator(adjoint(matching ∘ A)) == adjoint(A) ∘ adjoint(matching)
end

@testset "Scoped adjoint boundedness and real scalar coefficients" begin
    C = ComplexField()
    H = InnerProductSpace(VectorSpace(:H, C), :standard; complete=true)
    plain = Map(:plain, End(H))
    @test_throws ArgumentError adjoint(plain)
    scope = extend(Relations(), Assumption(plain, Bounded(5)))
    dagger = adjoint(plain; relations=scope)
    @test any(condition -> condition.subject == plain && condition.property.predicate === :bounded,
              domain_conditions(dagger))
    @test isempty(domain_conditions(dagger, scope))
    @test bound(dagger, scope) == 5
    @test !hasprop(plain, Bounded(5))
    @test !isbounded(plain)

    R = RealField()
    V = InnerProductSpace(VectorSpace(:V, R), :standard;
                          properties=(FiniteDimensional(R, 1),))
    T = Map(:T, BoundedHom(V, V))
    @test simplify_operator(adjoint(3 * T)) == 3 * adjoint(T)
end
