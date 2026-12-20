struct TestFunctionSpace <: AbstractFunctionSpace
    domain::AbstractSpace
    codomain::AbstractSpace
end

SymbolicQuantumTheory.domain(space::TestFunctionSpace) = space.domain
SymbolicQuantumTheory.codomain(space::TestFunctionSpace) = space.codomain

test_function_space(X, Y) =
    Space(Maps(X, Y), TestFunctionSpace(X, Y))

@testset "Named points and membership" begin
    X, Y = Space.((:X, :Y))
    normalized = Property(:normalized, :standard)
    membership = Membership(Y)
    x = Point(X, :x; properties=(membership, normalized))
    equivalent = Point(Space(:X), :x; properties=(normalized, membership, normalized))
    @test x.method === identity
    @test x.arguments == (:x,)
    @test x.space === X
    @test x == equivalent
    @test isequal(x, equivalent)
    @test hash(x) == hash(equivalent)
    @test length(x.properties) == 2
    @test hasprop(x, normalized)
    @test satisfies(x, normalized)
    @test belongs(x, X)
    @test belongs(x, Y)
    @test x.space === X
    @test !belongs(Point(X, :x), Y)
    @test !belongs(x, Space(:Y; properties=(Property(:marked),)))
    @test x != Point(X, :x; properties=(membership, Property(:normalized, :other)))
    @test x != Point(Y, :x; properties=x.properties)
    @test x != Point(X, :other; properties=x.properties)
    @test x != Point(X, :x)
    @test identitymap(Y)(x) === x
end

@testset "Function spaces and named maps" begin
    X, Y = Space.((:X, :Y))
    functions = Maps(X, Y)
    specialized = test_function_space(X, Y)
    f = Map(:f, X, Y)
    g = Map(:f, specialized)
    @test functions isa Space{MapSpace}
    @test hasstructure(functions, AbstractFunctionSpace)
    @test functions.method === Maps
    @test functions.arguments == (X, Y)
    @test Maps(Y, X) != functions
    @test Map(:f, Maps(Space(:X), Space(:Y))) == f
    @test domain(functions) == f.domain == domain(f) == X
    @test codomain(functions) == f.codomain == codomain(f) == Y
    @test f.method === identity
    @test f.arguments == (:f,)
    @test f.space == functions
    @test f != g
    @test g.space === specialized
    @test g == Map(:f, test_function_space(Space(:X), Space(:Y)))
    @test (identitymap(Y) ∘ g).space === specialized
    @test (g ∘ identitymap(X)).space === specialized
    @test belongs(g, specialized)
    @test belongs(g, functions)
    @test !belongs(g, Maps(Y, X))
    @test g.space === specialized
    @test !belongs(f, specialized)
    member = Map(:member, X, Y; properties=(Membership(specialized),))
    @test belongs(member, specialized)
    @test member.space == functions
    @test identitymap(specialized)(member) === member
    @test_throws ArgumentError Map(:invalid, X, Y; properties=(Membership(Maps(Y, X)),))
    @test_throws ArgumentError Map(:unsupported, X)
    @test_throws ArgumentError Map(:bad, Space(functions, MapSpace(Y, X)))

    decorated = Space(functions, TestTopology((:open,)))
    decorated_map = Map(:decorated, decorated)
    @test decorated_map.space === decorated
    @test domain(decorated) == domain(decorated_map) == X
    @test codomain(decorated) == codomain(decorated_map) == Y
    @test belongs(decorated_map, functions)

    p, q = Injective(), Property(:marked, :standard)
    declared = Map(:f, functions; properties=(p, q))
    equivalent = Map(:f, X, Y; properties=(q, p, q))
    @test declared == equivalent
    @test isequal(declared, equivalent)
    @test hash(declared) == hash(equivalent)
    @test length(declared.properties) == 2
    @test declared != f
    @test declared != Map(:f, functions; properties=(p, Property(:marked, :other)))
end

@testset "Notebook display" begin
    X, Y, Z = Space.((:X, :Y, :Z))
    x, y = Point(X, :x), Point(Y, :y)
    f, g = Map(:f, X, Y), Map(:g, Y, Z)
    F = Map(:F, X, Maps(Y, Z))
    mime = MIME"text/plain"()

    @test sprint(show, mime, x) == "x ∈ X"
    @test sprint(show, mime, f(x)) == "f(x) ∈ Y"
    @test sprint(show, mime, g ∘ f) == "(g ∘ f) : X → Z"
    @test sprint(show, mime, F) == "F : X → Maps(Y, Z)"
    @test sprint(show, mime, F(x)) == "F(x) : Y → Z"
    @test sprint(show, mime, F(x)(y)) == "F(x)(y) ∈ Z"
end

@testset "Map signatures" begin
    X, Y, R, C = Space.((:X, :Y, :R, :C))
    f = Map(:f, X, Y)
    @test f.signature.spaces == (X,)
    @test f.signature.field === nothing
    @test isempty(f.signature.linear)
    @test isempty(f.signature.conjugate_linear)

    linear = Signature((X,); field=C, linear=(1,))
    conjugate = Signature((X,); field=C, conjugate_linear=(1,))
    signed = Map(:f, X, Y; signature=linear)
    equivalent = Map(:f, X, Y; signature=Signature((Space(:X),); field=Space(:C), linear=(1,)))
    @test signed == equivalent
    @test hash(signed) == hash(equivalent)
    @test signed != f
    @test signed != Map(:f, X, Y; signature=conjugate)
    @test signed != Map(:f, X, Y; signature=Signature((X,); field=R, linear=(1,)))
    @test linear == Signature((X,), C, [1, 1], ())
    @test_throws ArgumentError Signature(())
    @test_throws ArgumentError Signature((X,); linear=(1,))
    @test_throws ArgumentError Signature((X,); field=C, linear=(true,))
    @test_throws ArgumentError Signature((X,); field=C, linear=(0,))
    @test_throws ArgumentError Signature((X,); field=C, conjugate_linear=(2,))
    @test_throws ArgumentError Signature((X,); field=C, linear=(1,), conjugate_linear=(1,))
    @test_throws ArgumentError Map(:f, X, Y; signature=Signature((Y,)))
    @test_throws ArgumentError Map(:f, X, Y; signature=Signature((X, Y)))
end

@testset "Evaluation of points and maps" begin
    X, Y, Z, W = Space.((:X, :Y, :Z, :W))
    x, y = Point(X, :x), Point(Y, :y)
    f, g = Map(:f, X, Y), Map(:g, Y, Z)
    fx = f(x)
    @test fx isa Point
    @test fx.method === evaluate
    @test fx.arguments === (f, x)
    @test fx.space === Y
    @test belongs(fx, Y)
    @test fx == f(Point(Space(:X), :x))
    @test hash(fx) == hash(f(Point(Space(:X), :x)))
    @test fx != f(Point(X, :x; properties=(Property(:marked),)))
    @test identitymap(X)(x) === x
    @test identitymap(X)(x) === (identitymap(X) ∘ identitymap(X))(x)
    @test identitymap(X)(y).arguments == (identitymap(X), y)
    @test f(y).arguments == (f, y)
    @test g(f).arguments == (g, f)

    composite = g ∘ f
    evaluated = composite(x)
    @test evaluated.method === evaluate
    @test evaluated.arguments === (composite, x)
    @test evaluated.space === Z

    F = Map(:F, X, Maps(Y, Z); properties=(Injective(),))
    Fx = F(x)
    @test Fx isa AbstractMap
    @test Fx.method === evaluate
    @test Fx.arguments === (F, x)
    @test Fx.space === F.codomain
    @test domain(Fx) == Y
    @test codomain(Fx) == Z
    @test isempty(Fx.properties)
    @test belongs(Fx(y), Z)
    @test Fx(y).arguments === (Fx, y)

    functional = Map(:functional, Maps(Y, Z), W)
    @test functional(g) isa Point
    @test functional(g).arguments === (functional, g)
    @test belongs(functional(Fx), W)
    @test identitymap(Maps(Y, Z))(g) === g
    @test_throws ArgumentError functional(f)
    @test_throws ArgumentError functional(Point(Y, :not_a_map))
    @test Fx(x).arguments == (Fx, x)
    @test_throws ArgumentError Point(Maps(Y, Z), :not_a_map)
    @test_throws ArgumentError Point(Y, :not_a_map; properties=(Membership(Maps(Y, Z)),))

    specialized = test_function_space(Y, Z)
    G = Map(:G, Maps(Y, Z), specialized)
    Gg = G(g)
    @test Gg isa AbstractMap
    @test Gg.space === specialized
    @test Gg.arguments === (G, g)
    @test belongs(Gg(y), Z)
end
