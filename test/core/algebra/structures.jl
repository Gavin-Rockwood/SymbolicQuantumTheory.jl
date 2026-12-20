@testset "Fields and vector operation maps" begin
    R, C = RealField(), ComplexField()
    @test R != C
    @test belongs(2, R)
    @test belongs(2, C)
    @test !belongs(im, R)
    @test belongs(im, C)
    @test zero(R) == zero(C) == 0
    @test one(R) == one(C) == 1
    @test multiplication(R)(2, 3) == 6
    @test addition(C)(im, 2) == 2 + im

    V = VectorSpace(:V, R)
    W = VectorSpace(:W, R)
    @test V == VectorSpace(:V, RealField())
    @test hash(V) == hash(VectorSpace(:V, RealField()))
    @test V != VectorSpace(:V, C)
    @test hasstructure(V, VectorSpaceStructure)
    @test hasstructure(V, GroupStructure)
    @test structure(V, GroupStructure) == structure(V, VectorSpaceStructure)
    @test scalar_field(V) == R
    @test satisfies(V, AbelianGroup())
    @test !hasprop(V, AbelianGroup())
    @test !satisfies(Space(:bare), AbelianGroup())

    a = addition(V)
    μ = scalar_multiplication(V)
    @test a == addition(V)
    @test hash(a) == hash(addition(V))
    @test a.method === addition
    @test a.arguments == (V,)
    @test domain(a) == V × V
    @test codomain(a) == V
    @test μ.method === scalar_multiplication
    @test μ.arguments == (V,)
    @test domain(μ) == R × V
    @test codomain(μ) == V
    @test domain(additive_inverse(V)) == codomain(additive_inverse(V)) == V

    v, w = Point(V, :v), Point(V, :w)
    @test a(v, w) == v + w
    @test μ(2, v) == 2 * v
    @test belongs(zero(V), V)

    T = Map(:T, Hom(V, W))
    M = T ∘ a
    @test domain(M) == V × V
    @test codomain(M) == W
    @test T(v + w) == T(v) + T(w)
    @test M(v, w) == T(v) + T(w)
    @test (T ∘ μ)(2, v) == 2 * T(v)

    Z = VectorSpace(:Z, R)
    U = Map(:U, Hom(W, Z))
    left, right = (U ∘ T) ∘ a, U ∘ (T ∘ a)
    expected = U(T(v)) + U(T(w))
    @test left == right
    @test left(v, w) == expected
    @test right(v, w) == expected

    plain = Map(:T, V, W)
    @test plain(v + w) != plain(v) + plain(w)
end

@testset "Explicit selection of vector structures" begin
    R = RealField()
    base = Space(:V)
    ordinary = VectorSpaceStructure(R, :ordinary)
    alternate = VectorSpaceStructure(R, :alternate)
    @test ordinary != alternate
    for structures in ((ordinary, alternate), (alternate, ordinary))
        V = Space(base, structures)
        @test hasstructure(V, VectorSpaceStructure)
        @test_throws ArgumentError structure(V, GroupStructure)
        @test_throws ArgumentError scalar_field(V)
        @test_throws ArgumentError addition(V)
        @test_throws ArgumentError scalar_multiplication(V)
        @test scalar_field(V, alternate) == R

        first_op = addition(V, ordinary)
        second_op = addition(V, alternate)
        @test first_op != second_op
        @test first_op.arguments == (V, ordinary)
        @test second_op.arguments == (V, alternate)
        @test domain(first_op) == domain(second_op) == V × V
        @test codomain(first_op) == codomain(second_op) == V
        first_scale = scalar_multiplication(V, ordinary)
        second_scale = scalar_multiplication(V, alternate)
        @test first_scale != second_scale

        v, w = Point(V, :v), Point(V, :w)
        @test first_op(v, w) != second_op(v, w)
        @test first_scale(2, v) != second_scale(2, v)
        @test belongs(first_op(v, w), V)
        @test belongs(second_scale(2, v), V)
    end
end

@testset "Abstract scalar field membership remains open" begin
    field = Space(Space(:F), FieldStructure(:abstract))
    native_real = Assumption(2, Membership(field))
    @test !belongs(2, field)
    @test condition_status(native_real) === Unresolved
    @test condition_status(native_real, extend(Relations(), native_real)) === Established
end
