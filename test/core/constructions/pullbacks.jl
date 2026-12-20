@testset "Pullback defining maps and concrete points" begin
    R, S = Space.((:R, :S))
    id = identitymap(R)
    square = concrete_map(abs2, R, R)
    diagonal, parabola = pullback(id, id), pullback(square, id)
    @test diagonal.method === pullback
    @test parabola.arguments === (square, id)
    @test diagonal != parabola
    @test parabola != pullback(id, square)
    @test parabola == pullback(concrete_map(abs2, Space(:R), Space(:R)), identitymap(Space(:R)))
    @test hash(parabola) == hash(pullback(square, id))
    @test_throws DimensionMismatch pullback(id, identitymap(S))

    two, four = concrete_point(R, 2), concrete_point(R, 4)
    @test square(two) == four
    @test square(Point(R, :x)).method === evaluate
    @test belongs((two, four), parabola)
    @test !belongs((two, four), diagonal)
    @test belongs(productpoint(two, four), parabola)
    @test !belongs(productpoint(two, four), diagonal)
    @test !belongs((two,), parabola)
    @test !belongs((concrete_point(S, 2), four), parabola)
    @test_throws ArgumentError pullback_point(diagonal, two, four)
    p = pullback_point(parabola, two, four)
    @test p.space === parabola
    @test isempty(domain_conditions(p))
    @test projection(parabola, 1)(p) === two
    @test projection(parabola, 2)(p) === four

    root = concrete_map(sqrt, R, R)
    @test !belongs((concrete_point(S, -1), four), pullback(root, id))
end

@testset "Pullback pairings are guarded by their compatibility equation" begin
    W, X, Y, Z = Space.((:W, :X, :Y, :Z))
    f, g = Map(:f, X, Z), Map(:g, Y, Z)
    a, b = Map(:a, W, X), Map(:b, W, Y)
    P = pullback(f, g)
    p, q = projection(P, 1), projection(P, 2)
    @test p.domain === P
    @test q.domain === P
    @test p.codomain === X
    @test q.codomain === Y
    @test condition_status(Assumption(f ∘ p, EqualTo(g ∘ q))) === Established
    @test condition_status(Assumption(g ∘ q, EqualTo(f ∘ p))) === Established
    @test isempty(domain_conditions(pullback_pair(P, p, q)))
    @test (f ∘ p) != (g ∘ q)
    unrelated = pullback(Map(:other, X, Z), g)
    @test condition_status(Assumption(f ∘ p, EqualTo(g ∘ projection(unrelated, 2)))) === Unresolved
    @test_throws ArgumentError projection(P, 0)
    @test_throws ArgumentError projection(P, 3)
    @test_throws ArgumentError projection(P, true)
    @test_throws DimensionMismatch pullback_pair(P, a, Map(:b, X, Y))
    @test_throws DimensionMismatch pullback_pair(P, a, Map(:b, W, Z))

    pair = pullback_pair(P, a, b)
    @test pair.arguments === (P, a, b)
    @test pair.domain === W
    @test pair.codomain === P
    lhs, rhs = f ∘ a, g ∘ b
    condition = Assumption(lhs, EqualTo(rhs))
    @test domain_conditions(pair) == (condition,)
    @test simplify_projection(p ∘ pair) == p ∘ pair
    @test simplify_projection(q ∘ pair) == q ∘ pair
    @test rewrite_once(p ∘ pair, RewriteRule(p ∘ pair, a))[1] == p ∘ pair

    w = Point(W, :w)
    pending = p(pair(w))
    @test pending.method === evaluate
    @test domain_conditions(pending) == (condition,)

    R = Relations(; equations=(Equation(rhs, lhs),))
    @test isempty(domain_conditions(pair, R))
    @test pullback_pair(P, a, b, R) == pair
    @test simplify_projection(p ∘ pair, R) === a
    @test simplify_projection(q ∘ pair, R) === b
    @test evaluate(p, pair(w), R) == a(w)
    @test evaluate(q, pair(w), R) == b(w)
    @test domain_conditions(pair) == (condition,)

    reversed_condition = Assumption(rhs, EqualTo(lhs))
    @test condition_status(reversed_condition, R) === Established
    @test condition_status(condition, Relations(; assumptions=(reversed_condition,))) === Established
    denied = Relations(; assumptions=(Assumption(rhs, Not(EqualTo(lhs))),))
    @test condition_status(condition, denied) === Contradicted
    @test_throws ArgumentError pullback_pair(P, a, b, denied)
    @test_throws ArgumentError evaluate(p, pair(w), denied)
    @test simplify_projection(p ∘ pair, denied) == p ∘ pair
end

@testset "Pullback block coordinates and defining-map requirements" begin
    U, V, W, Z = Space.((:U, :V, :W, :Z))
    X = productspace(U, V)
    f, g = Map(:f, X, Z), Map(:g, V, Z)
    P = pullback(f, g)
    a, b = Map(:a, W, X), Map(:b, W, V)
    pair = pullback_pair(P, a, b)
    p = projection(P, 1)
    @test p.codomain === X
    @test simplify_projection(p ∘ pair, Relations(; equations=(Equation(f ∘ a, g ∘ b),))) === a

    x, y = productpoint(Point(U, :u), Point(V, :v)), Point(V, :v)
    equality = Relations(; equations=(Equation(f(x), g(y)),))
    point = pullback_point(P, x, y)
    @test !isempty(domain_conditions(point))
    @test !belongs((x, y), P)
    @test belongs((x, y), P, equality)
    @test belongs(productpoint(x, y), P, equality)
    @test evaluate(p, point, equality) === x
    @test projection(X, 2)(evaluate(p, point, equality)) == y

    T, S = Space.((:T, :S))
    F = Map(:F, T, Maps(U, Z))
    s = Point(S, :s)
    pending_definition = F(s)
    requirement = Assumption(s, Membership(T))
    Q = pullback(pending_definition, pending_definition)
    c = Map(:c, W, U)
    guarded = pullback_pair(Q, c, c)
    @test domain_conditions(guarded) == (requirement,)
    @test domain_conditions(projection(Q, 1)) == (requirement,)
    @test simplify_projection(projection(Q, 1) ∘ guarded) == projection(Q, 1) ∘ guarded
    admitted = Relations(; assumptions=(requirement,))
    @test simplify_projection(projection(Q, 1) ∘ guarded, admitted) === c
end
