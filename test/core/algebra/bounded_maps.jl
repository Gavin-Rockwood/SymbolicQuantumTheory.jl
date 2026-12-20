@testset "Boundedness of contiguous subchains" begin
    C = ComplexField()
    H = InnerProductSpace(VectorSpace(:H∞, C), :standard; complete=true)
    f = Map(:f, Hom(H, C); properties=(Bounded(),))
    undetermined = Map(:plain_functional, Hom(H, C))
    g = Map(:g, Hom(C, H))
    h = Map(:h, End(H))
    left = (h ∘ g) ∘ f
    right = h ∘ (g ∘ f)

    @test isbounded(g)
    @test isbounded(h ∘ g)
    @test !isbounded(h)
    @test !isbounded(undetermined)
    @test !isbounded(g ∘ undetermined)
    @test isbounded(left) && isbounded(right)
    @test satisfies(left, Bounded()) && satisfies(right, Bounded())
    @test left == right
    @test bound(left) === nothing
    @test !hasprop(h, Bounded())
end

@testset "Explicit bounds, map spaces and local evidence" begin
    C = ComplexField()
    H, K, L = (InnerProductSpace(VectorSpace(name, C), :standard) for name in (:H, :K, :L))
    A = Map(:A, Hom(H, K); properties=(Bounded(2),))
    B = Map(:B, Hom(K, L); properties=(Bounded(3),))

    @test isbounded(A) && isbounded(B)
    @test bound(A) == 2
    @test bound(B ∘ A) == 6
    @test isbounded(B ∘ A)
    @test hasprop(A, Bounded(2))
    @test !hasprop(A, Bounded())

    declared = Map(:bounded, BoundedHom(H, K))
    @test isbounded(declared)
    @test belongs(declared, Hom(H, K))
    @test belongs(declared, Maps(H, K))
    @test !hasprop(declared, Bounded())
    @test identitymap(Hom(H, K))(declared) === declared

    plain = Map(:plain, Hom(K, L))
    scope = extend(Relations(), Assumption(plain, Bounded(4)))
    @test !isbounded(plain)
    @test isbounded(plain, scope)
    @test bound(plain ∘ A, scope) == 8
    @test bound(plain ∘ A) === nothing

    for invalid in (-1, Inf, NaN)
        @test_throws ArgumentError Bounded(invalid)
    end
end

@testset "Numeric bounds for sums and adjoints" begin
    C = ComplexField()
    H = InnerProductSpace(VectorSpace(:H, C), :standard; complete=true)
    A = Map(:A, End(H); properties=(Bounded(2),))
    B = Map(:B, End(H); properties=(Bounded(3),))
    @test bound(A + B) == 5
    @test bound(2 * A + 3 * B) == 13
    @test bound(adjoint(A)) == 2
end
