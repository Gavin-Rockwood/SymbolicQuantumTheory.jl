@testset "Pending and rejected domain requirements" begin
    X, Y, Z = Space.((:X, :Y, :Z))
    y = Point(Y, :y)
    f, g = Map(:f, X, Y), Map(:g, Y, Z)
    condition = Assumption(y, Membership(X))
    pending = f(y)

    @test domain_conditions(pending) == (condition,)
    @test condition_status(condition, Relations()) === Unresolved
    @test domain_conditions(g(pending)) == (condition,)
    @test identitymap(Y)(pending) === pending
    @test domain_conditions(identitymap(Y)(pending)) == (condition,)
    @test domain_conditions(identitymap(X)(y)) == (condition,)
    @test isempty(domain_conditions(f(Point(X, :x))))
    @test !hasprop(y, Membership(X))
    @test !belongs(y, X)

    allowed = extend(Relations(), condition)
    @test condition_status(condition, allowed) === Established
    @test isempty(domain_conditions(pending, allowed))
    @test isempty(domain_conditions(evaluate(f, y, allowed), allowed))
    @test evaluate(identitymap(X), y, allowed) === y
    @test domain_conditions(pending) == (condition,)
    @test !belongs(y, X)

    rejected = extend(Relations(), Assumption(y, Not(Membership(X))))
    @test condition_status(condition, rejected) === Contradicted
    @test_throws ArgumentError evaluate(f, y, rejected)
    @test_throws ArgumentError evaluate(g, pending, rejected)
    @test_throws ArgumentError evaluate(identitymap(X), y, rejected)
    @test_throws ArgumentError f(Point(Y, :outside; properties=(Not(Membership(X)),)))

    as_argument = Map(:H, Maps(Y, Z), Z)
    @test_throws ArgumentError as_argument(f)
    @test_throws ArgumentError as_argument(y)
    @test_throws DimensionMismatch f ∘ g
end

@testset "Rewrites preserve unresolved domain requirements" begin
    X, Y, Z = Space.((:X, :Y, :Z))
    x = Point(Y, :x; properties=(Membership(X),))
    y, z = Point(Y, :y), Point(Z, :z)
    f = Map(:f, X, Z)
    pending = f(y)
    condition = Assumption(y, Membership(X))
    rule = RewriteRule(pending, z)
    equation = Equation(pending, z)

    empty_relations = Relations()
    skipped, unchanged = rewrite_once(pending, rule, empty_relations)
    @test skipped === pending
    @test unchanged === empty_relations
    @test isempty(unchanged.assumptions)
    without_membership = extend(empty_relations, equation)
    @test first(substitute(pending, pending, z, without_membership)) === pending

    with_membership = extend(without_membership, condition)
    @test first(rewrite_once(pending, rule, with_membership)) == z
    @test first(substitute(pending, pending, z, with_membership)) == z
    @test domain_conditions(pending) == (condition,)
    @test isempty(without_membership.assumptions)

    exchange = Equation(x, y)
    scoped = extend(Relations(), exchange, condition)
    rebuilt, retained = substitute(f(x), x, y, scoped)
    @test rebuilt == pending
    @test isempty(domain_conditions(rebuilt, retained))
    @test domain_conditions(rebuilt) == (condition,)
    @test !belongs(y, X)
end
