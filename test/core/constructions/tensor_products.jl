import TermInterface

@testset "Ordered tensor spaces and pure vectors" begin
    F = RealField()
    V, W, X = (VectorSpace(name, F) for name in (:V, :W, :X))
    v, w, x = Point(V, :v), Point(W, :w), Point(X, :x)
    T = tensor(V, W, X)
    @test (V ⊗ W) ⊗ X == V ⊗ (W ⊗ X) == T
    @test tensor_factors(T) == (V, W, X)
    @test hash((V ⊗ W) ⊗ X) == hash(V ⊗ (W ⊗ X))
    @test V ⊗ W != W ⊗ V
    @test tensor(V, W; field=F) == V ⊗ W
    @test scalar_field(T) == F
    @test tensor_factors(V ⊗ V) == (V, V)
    @test tensor_factors((V × W) ⊗ X) == (V × W, X)

    vwx = v ⊗ w ⊗ x
    @test vwx == v ⊗ (w ⊗ x)
    @test hash(vwx) == hash(v ⊗ (w ⊗ x))
    @test vwx.space == T
    @test tensor_factors(vwx) == (v, w, x)
    pure = tensor_map(T)
    @test domain(pure) == V × W × X
    @test codomain(pure) == T
    @test pure.signature.spaces == (V, W, X)
    @test pure.signature.linear == (1, 2, 3)
    @test pure(v, w, x) == vwx
    @test (2 * v) ⊗ (3 * w) == 6 * (v ⊗ w)
    @test zero(V) ⊗ w == zero(V ⊗ W)

    u = Point(V, :u)
    deferred = (v + u) ⊗ w
    @test belongs(deferred, V ⊗ W)
    @test tensor_factors(deferred) == (v + u, w)
    @test deferred != (v ⊗ w) + (u ⊗ w)
    @test TermInterface.maketerm(Point, (v ⊗ w).method, (u, w),
                                 TermInterface.metadata(v ⊗ w)) == u ⊗ w

    opaque = Point(V ⊗ W, :opaque)
    @test tensor_factors(opaque ⊗ x) == (opaque, x)
    @test (opaque ⊗ x).space == T

    other_field = Space(Space(:K), FieldStructure(:abstract))
    other = VectorSpace(:other, other_field)
    @test_throws ArgumentError V ⊗ other
    @test_throws ArgumentError tensor(V, W; field=ComplexField())

    U₂ = VectorSpace(:U₂, F; properties=(FiniteDimensional(F, 2),))
    U₃ = VectorSpace(:U₃, F; properties=(FiniteDimensional(F, 3),))
    @test satisfies(U₂ ⊗ U₃, FiniteDimensional(F, 6))
end

@testset "Tensor maps, blocks, and interchange" begin
    F = RealField()
    V, W, X, Y = (VectorSpace(name, F) for name in (:V, :W, :X, :Y))
    v, w = Point(V, :v), Point(W, :w)
    f, g = Map(:f, Hom(V, X)), Map(:g, Hom(W, Y))
    T = V ⊗ W
    product = f ⊗ g
    @test domain(product) == T
    @test codomain(product) == X ⊗ Y
    @test islinear(product, F)
    @test product.signature.spaces == (T,)
    @test product(v ⊗ w) == f(v) ⊗ g(w)
    @test product((v + Point(V, :u)) ⊗ w) ==
          (f(v) ⊗ g(w)) + (f(Point(V, :u)) ⊗ g(w))
    opaque = Point(T, :opaque)
    @test product(opaque).arguments == (product, opaque)
    @test_throws ArgumentError Map(:nonlinear, V, X) ⊗ g

    block = Map(:block, End(T))
    x = Point(X, :x)
    @test (block ⊗ identitymap(X))(opaque ⊗ x) == block(opaque) ⊗ x

    A, C = Map(:A, End(V)), Map(:C, End(V))
    B = Map(:B, End(W))
    A₁, C₁, B₂ = embed(A, T, 1), embed(C, T, 1), embed(B, T, 2)
    empty_rules = tensor_rules(T, Algebra(), Algebra())
    @test embed(A, T) == A₁
    @test A₁(v ⊗ w) == A(v) ⊗ w
    @test B₂(v ⊗ w) == v ⊗ B(w)
    @test_throws DimensionMismatch embed(A, T, 2)
    @test_throws ArgumentError embed(A, V ⊗ V)
    @test embed(A, V ⊗ V, 1) != embed(A, V ⊗ V, 2)
    @test simplify(identitymap(V) ⊗ identitymap(W), empty_rules) == identitymap(T)
    @test simplify(A₁ ∘ B₂, empty_rules) == simplify(B₂ ∘ A₁, empty_rules) == A ⊗ B
    @test simplify(A₁ ∘ (B₂ ∘ C₁), empty_rules) == (A ∘ C) ⊗ B
    @test simplify(C₁ ∘ (B₂ ∘ A₁), empty_rules) == (C ∘ A) ⊗ B
    connected = A₁ ∘ (block ∘ B₂)
    @test simplify(connected, empty_rules) == connected
end

@testset "Keyed tensor spaces, vectors, and maps" begin
    F = RealField()
    V, W = VectorSpace(:V, F), VectorSpace(:W, F)
    v, w = Point(V, :v), Point(W, :w)
    T = indexed_tensor(:left => V, :right => W)
    reverse = indexed_tensor(:right => W, :left => V)
    @test T == reverse
    @test hash(T) == hash(reverse)
    @test length(Set((T, reverse))) == 1
    @test Set(tensor_factors(T)) == Set((:left => V, :right => W))
    @test T != indexed_tensor(:left => W, :right => V)
    @test T != V ⊗ W
    @test_throws ArgumentError indexed_tensor(:left => V, :left => W)

    state = indexed_tensor(:left => v, :right => w)
    reversed_state = indexed_tensor(:right => w, :left => v)
    @test state == reversed_state
    @test hash(state) == hash(reversed_state)
    @test Set(tensor_factors(state)) == Set((:left => v, :right => w))
    @test state.space == T

    A, B = Map(:A, End(V)), Map(:B, End(W))
    mapped = indexed_tensor(:left => A, :right => B)
    @test mapped == indexed_tensor(:right => B, :left => A)
    @test mapped(state) == indexed_tensor(:left => A(v), :right => B(w))
    @test embed(A, reverse, :left) == embed(A, T, :left)
    @test embed(B, reverse, :right)(state) == indexed_tensor(:left => v, :right => B(w))
    @test_throws ArgumentError embed(A, T, :missing)
end
