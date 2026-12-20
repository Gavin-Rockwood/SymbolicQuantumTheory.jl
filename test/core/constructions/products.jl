@testset "Cartesian spaces and indexed projections" begin
    X, Y, Z = Space.((:X, :Y, :Z))
    XYZ = productspace(X, Y, Z)
    @test (X × Y) × Z == X × (Y × Z) == XYZ
    @test isequal((X × Y) × Z, X × (Y × Z))
    @test hash((X × Y) × Z) == hash(X × (Y × Z))
    @test length(Set(((X × Y) × Z, X × (Y × Z), XYZ))) == 1
    @test factors(XYZ) == XYZ.arguments == (X, Y, Z)
    @test X × Y != Y × X

    x, x′ = Point(X, :x), Point(X, :x′)
    repeated = X × X
    first_projection = projection(repeated, 1)
    second_projection = projection(repeated, 2)
    @test first_projection != second_projection
    @test length(Set((first_projection, second_projection))) == 2
    @test domain(first_projection) == domain(second_projection) == repeated
    @test codomain(first_projection) == codomain(second_projection) == X
    @test first_projection(x, x′) === x
    @test second_projection(x, x′) === x′

    y, z = Point(Y, :y), Point(Z, :z)
    point = productpoint(x, y, z)
    @test projection(XYZ, (1, 2)) == projection(XYZ, 1, 2)
    @test codomain(projection(XYZ, 1, 2)) == X × Y
    @test codomain(projection(XYZ, 2, 3)) == Y × Z
    @test projection(XYZ, 1, 2)(point) == productpoint(x, y)
    @test projection(XYZ, 2, 3)(point) == productpoint(y, z)
    @test projection(XYZ, 3, 1)(point) == productpoint(z, x)

    @test_throws ArgumentError projection(XYZ, 0)
    @test_throws ArgumentError projection(XYZ, 4)
    @test_throws ArgumentError projection(XYZ, ())
    @test projection(XYZ, 1, 1)(point) == productpoint(x, x)
end

@testset "Product points and signature boundaries" begin
    X, Y, Z, W, R = Space.((:X, :Y, :Z, :W, :R))
    XY = X × Y
    XYZ = XY × Z
    x, y, z = Point(X, :x), Point(Y, :y), Point(Z, :z)
    p = productpoint(x, y, z)

    @test p.space == XYZ
    @test p.arguments == (x, y, z)
    @test p == productpoint(productpoint(x, y), z)
    @test p == productpoint(x, productpoint(y, z))
    @test hash(p) == hash(productpoint(x, productpoint(y, z)))
    @test belongs(p, XYZ)
    @test p != productpoint(y, x, z)

    default = Map(:h, XYZ, W)
    marked = Map(:h, XYZ, W; signature=Signature((XY, Z); field=R, linear=(2,)))
    @test default.signature.spaces == (XYZ,)
    @test isempty(default.signature.linear)
    @test isempty(default.signature.conjugate_linear)
    @test marked.signature.spaces == (XY, Z)
    @test marked.signature.linear == (2,)
    @test marked != default
    @test marked != Map(:h, XYZ, W; signature=Signature((X, Y × Z); field=R, linear=(2,)))
    @test_throws ArgumentError Map(:h, XYZ, W; signature=Signature((Z, XY)))
    @test_throws ArgumentError Map(:h, XYZ, W; signature=Signature((XY, X)))
    @test_throws ArgumentError Map(:h, XYZ, W; signature=Signature((XY,)))

    for h in (default, marked)
        values = (h(x, y, z), h((x, y), z), h(x, (y, z)), h((x, y, z)), h(p))
        @test all(value -> value == first(values), values)
        @test all(value -> isequal(value.arguments, (h, p)), values)
        @test all(value -> hash(value) == hash(first(values)), values)
        @test all(value -> value.space == W && isempty(domain_conditions(value)), values)
    end

    @test_throws ArgumentError default((x, y))
    @test_throws ArgumentError default(x, y, z, x)

    named_block = Point(XY, :u)
    named_product = Point(XYZ, :v)
    block_input = default(named_block, z).arguments[2]
    @test block_input.arguments == (projection(XY, 1)(named_block),
                                    projection(XY, 2)(named_block), z)
    @test projection(XYZ, 1, 2)(named_block, z) === named_block
    @test projection(XYZ, 3)(named_block, z) === z
    @test projection(XYZ, 1, 2)(named_product).arguments == (projection(XYZ, 1, 2), named_product)
    @test isempty(domain_conditions(default(named_block, z)))
    @test default(named_block, z) == default((named_block, z))
end

@testset "Product maps, pairing and projection laws" begin
    W, X, Y, Z, A, B = Space.((:W, :X, :Y, :Z, :A, :B))
    XY = X × Y
    XYZ = XY × Z
    f, g = Map(:f, XY, A), Map(:g, Z, B)
    u = f × g
    @test u.method === ×
    @test u.arguments === (f, g)
    @test domain(u) == XYZ
    @test codomain(u) == A × B

    x, y, z = Point(X, :x), Point(Y, :y), Point(Z, :z)
    result = u(x, (y, z))
    @test result == productpoint(f(x, y), g(z))
    @test result == u((x, y), z)
    @test result == u(productpoint(x, y, z))
    @test isempty(domain_conditions(result))
    @test simplify_projection(projection(A × B, 1) ∘ u) == f ∘ projection(XYZ, 1, 2)
    @test simplify_projection(projection(A × B, 2) ∘ u) == g ∘ projection(XYZ, 3)

    a, b = Map(:a, W, XY), Map(:b, W, Z)
    ω = Point(W, :ω)
    paired = pairing(a, b)
    @test domain(paired) == W
    @test codomain(paired) == XYZ
    @test paired(ω) == productpoint(a(ω), b(ω))
    @test simplify_projection(projection(XYZ, 1, 2) ∘ paired) == a
    @test simplify_projection(projection(XYZ, 3) ∘ paired) == b
    @test_throws DimensionMismatch pairing(a, g)

    h = Map(:h, W, XYZ)
    @test simplify_projection(pairing(projection(XYZ, 1, 2) ∘ h, projection(XYZ, 3) ∘ h)) == h
    @test simplify_projection(pairing(projection(XYZ, 1, 2), projection(XYZ, 3))) == identitymap(XYZ)
end

@testset "Product inputs with maps and pending requirements" begin
    X, Y, Z, W = Space.((:X, :Y, :Z, :W))
    x, y, z = Point(X, :x), Point(Y, :y), Point(Z, :z)
    f = Map(:f, X, Y)
    F = Maps(X, Y)
    input = F × X
    h = Map(:h, input, W)
    args = productpoint(f, x)
    @test h(f, x).arguments == (h, args)
    @test h(f, x) == h(args) == h((f, x))
    @test args.arguments[1] === f
    @test projection(input, 1)(args) === f
    @test projection(input, 2)(args) === x
    composed = Map(:g, Y, Y) ∘ f
    composed_input = h(composed, x).arguments[2]
    @test composed_input.arguments[1] === composed
    @test projection(input, 1)(composed_input).arguments === composed.arguments
    @test_throws ArgumentError h(Map(:bad, Y, X), x)
    mixed = Map(:mixed, input × Z, W)
    @test mixed((f, x), z) == mixed(f, (x, z))
    @test mixed(f, x, z).arguments == (mixed, productpoint(f, x, z))

    family = Map(:family, X, input)
    output = family(x)
    member = projection(input, 1)(output)
    @test member isa Map
    @test member.space == F
    @test member.arguments == (projection(input, 1), output)
    @test belongs(member(x), Y)

    XY = X × Y
    pending = productpoint(XY, x, z)
    condition = Assumption(z, Membership(Y))
    @test domain_conditions(pending) == (condition,)
    first_projection = projection(XY, 1)
    guarded = first_projection(pending)
    @test guarded != x
    @test domain_conditions(guarded) == (condition,)
    scope = extend(Relations(), condition)
    @test evaluate(first_projection, pending, scope) === x
    @test domain_conditions(pending) == (condition,)
    @test !belongs(z, Y)
    @test_throws ArgumentError productpoint(XY, x, Point(Z, :bad; properties=(Not(Membership(Y)),)))

    x′ = Point(X, :x′)
    premises = extend(Relations(), Equation(x, x′))
    product = productpoint(x, y)
    rewritten, retained = substitute(product, x, x′, premises)
    @test rewritten == productpoint(x′, y)
    @test retained === premises
end
