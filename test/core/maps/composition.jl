@testset "Map composition" begin
    X, Y, Z = Space(:X), Space(:Y), Space(:Z)
    f = Map(:f, X, Y)
    g = Map(:g, Space(:Y), Z)
    h = Map(:h, Z, X)

    @test (g ∘ f) isa AbstractMap
    @test domain(g ∘ f) == X
    @test codomain(g ∘ f) == Z
    @test (g ∘ f).arguments == (g, f)
    @test h ∘ (g ∘ f) == (h ∘ g) ∘ f
    @test identitymap(Y) ∘ f == f
    @test f ∘ identitymap(X) == f
    @test identitymap(X) ∘ identitymap(X) == identitymap(X)
    @test_throws DimensionMismatch f ∘ g

    different_Y = Space(:Y; properties=(Property(:connected),))
    @test_throws DimensionMismatch Map(:g, different_Y, Z) ∘ f
    @test_throws DimensionMismatch identitymap(different_Y) ∘ f
    @test_throws DimensionMismatch g ∘ identitymap(different_Y)
end

@testset "Composition trees and guarantees" begin
    X, Y, Z, W = Space.((:X, :Y, :Z, :W))
    injective = Injective()
    extra = Property(:marked, :any)
    f = Map(:f, X, Y; properties=(injective, extra))
    g = Map(:g, Y, Z; properties=(injective, extra))
    h = Map(:h, Z, W; properties=(injective, extra))
    gf, hg = g ∘ f, h ∘ g
    left, right = h ∘ gf, hg ∘ f

    @test left.method === (∘)
    @test left.arguments === (h, gf)
    @test right.arguments === (hg, f)
    @test factors(left) == factors(right) == (h, g, f)
    @test left.space == right.space == Maps(X, W)
    @test left.properties == right.properties == (injective,)
    @test hasprop(left, injective)
    @test satisfies(right, injective)
    @test !hasprop(left, extra)
    @test left == right
    @test isequal(left, right)
    @test hash(left, UInt(42)) == hash(right, UInt(42))
    @test length(Set((left, right))) == 1
    @test h ∘ g ∘ f == left
    @test !satisfies(h ∘ (Map(:g, Y, Z) ∘ f), injective)
    @test !satisfies(Map(:h, Z, W) ∘ gf, injective)
    @test !satisfies(hg ∘ Map(:f, X, Y), injective)

    u, v = Map(:u, X, X), Map(:v, X, X)
    @test u ∘ v != v ∘ u
    @test factors(u ∘ u) == (u, u)
    @test u ∘ u != u
    @test u != identitymap(X)
end

@testset "Identity maps and composition" begin
    X, Y = Space.((:X, :Y))
    id_X, id_Y = identitymap(X), identitymap(Y)
    signature = Signature((X,); field=Space(:R), linear=(1,))
    f = Map(:f, X, Y; signature, properties=(Property(:marked), Injective()))
    @test id_X.method === identitymap
    @test id_X.arguments == (X,)
    @test factors(id_X) == ()
    @test id_X != id_Y

    for (composite, operands) in ((id_Y ∘ f, (id_Y, f)), (f ∘ id_X, (f, id_X)))
        @test composite.method === (∘)
        @test composite.arguments === operands
        @test composite.space == f.space
        @test composite.signature == f.signature
        @test composite.properties == f.properties
        @test factors(composite) == (f,)
        @test composite == f
        @test isequal(composite, f)
        @test hash(composite) == hash(f)
    end

    @test (id_Y ∘ id_Y) ∘ f == id_Y ∘ (id_Y ∘ f) == f
    @test ((id_Y ∘ id_Y) ∘ (f ∘ (id_X ∘ id_X))).properties == f.properties
    @test (id_X ∘ (id_X ∘ id_X)).space == id_X.space
    @test (id_X ∘ (id_X ∘ id_X)).properties == id_X.properties
    @test hash(id_X ∘ id_X) == hash(id_X)
    @test_throws DimensionMismatch id_X ∘ f
    @test_throws DimensionMismatch f ∘ id_Y
    @test_throws DimensionMismatch id_Y ∘ id_X
    @test_throws DimensionMismatch (id_X ∘ id_X) ∘ f
end
