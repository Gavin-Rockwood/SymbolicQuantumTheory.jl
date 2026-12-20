@testset "Hom spaces and compatible composition" begin
    R, C = RealField(), ComplexField()
    V, W, Z = (VectorSpace(name, R) for name in (:V, :W, :Z))
    H = Hom(V, W)
    T, U = Map(:T, H), Map(:U, Hom(W, Z))
    @test H == Hom(R, V, W)
    @test scalar_field(H) == R
    @test domain(H) == V
    @test codomain(H) == W
    @test hasstructure(H, AbstractFunctionSpace)
    @test hasstructure(H, VectorSpaceStructure)
    @test !hasstructure(H, AlgebraStructure)
    @test belongs(T, H)
    @test belongs(T, Maps(V, W))
    @test islinear(T, R)
    @test satisfies(T, Linear(R))
    @test !hasprop(T, Linear(R))
    @test !islinear(T, C)
    @test identitymap(Maps(V, W))(T) === T
    @test T.space === H

    product = U ∘ T
    @test product.arguments == (U, T)
    @test product.space == Hom(R, V, Z)
    @test satisfies(product, Linear(R))
    @test belongs(product, Maps(V, Z))
    @test (identitymap(Z) ∘ product).space == product.space
    @test (product ∘ identitymap(V)).space == product.space
    @test_throws DimensionMismatch T ∘ U

    plain = Map(:plain, W, Z)
    @test (plain ∘ T).space == Maps(V, Z)
    @test !islinear(plain ∘ T, R)
    @test !belongs(plain, Hom(W, Z))
end

@testset "Endomorphism spaces and operator families" begin
    F = RealField()
    V = VectorSpace(:V, F)
    H = End(V)
    @test H == End(F, V) == Hom(F, V, V)
    @test hasstructure(H, AlgebraStructure)
    @test hasstructure(H, VectorSpaceStructure)
    @test domain(multiplication(H)) == H × H
    @test codomain(multiplication(H)) == H
    @test one(H) == identitymap(V)

    A, B = (Map(name, H) for name in (:A, :B))
    @test multiplication(H)(A, B) == A ∘ B
    @test A ∘ B != B ∘ A

    Time = Space(:Time)
    t = Point(Time, :t)
    family = Map(:family, Time, H)
    v = Point(V, :v)
    operator = family(t)
    @test operator isa Map
    @test operator.space == H
    @test islinear(operator, F)
    @test !islinear(family, F)
    @test operator.arguments == (family, t)
    @test operator(v) isa Point
    @test belongs(operator(v), V)
    @test operator(2 * v) == 2 * operator(v)
end

@testset "Field restrictions and scoped linearity" begin
    R, C = RealField(), ComplexField()
    V, W, Z = (VectorSpace(name, C) for name in (:V, :W, :Z))
    U = Map(:U, Hom(W, Z))
    declared = Map(:T, V, W; properties=(Linear(R),))
    @test hasprop(declared, Linear(R))
    @test belongs(declared, Hom(R, V, W))
    @test !belongs(declared, Hom(C, V, W))
    @test declared.space == Maps(V, W)

    implicit = Map(:T, V, W)
    chain = U ∘ implicit
    local_fact = Assumption(implicit, Linear(R))
    scope = extend(Relations(), local_fact)
    @test !islinear(implicit, R)
    @test !islinear(chain, R)
    @test islinear(implicit, R, scope)
    @test islinear(chain, R, scope)
    @test !islinear(chain, C, scope)
    @test belongs(implicit, Hom(R, V, W), scope)
    @test !hasprop(implicit, Linear(R))
    @test !hasprop(chain, Linear(R))

    v = Point(V, :v)
    @test evaluate(implicit, 2 * v, scope) == 2 * implicit(v)
    @test implicit(2 * v) != 2 * implicit(v)
    @test (U ∘ Map(:T, Hom(R, V, W))).space == Hom(R, V, Z)
    @test islinear(U ∘ declared, R)
    @test_throws ArgumentError Hom(C, VectorSpace(:real_only, R), V)
end
