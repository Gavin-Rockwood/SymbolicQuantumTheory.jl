using Symbolics: Num, @variables

@testset "Local equations and left-inverse substitution" begin
    W, X, Y = Space.((:W, :X, :Y))
    a = Map(:a, W, X)
    f = Map(:f, X, Y)
    g = Map(:g, Y, X)
    pair = g ∘ f
    id_X, id_Y = identitymap(X), identitymap(Y)
    equation = Equation(pair, id_X)
    @test equation == Equation(id_X, pair)
    @test hash(equation) == hash(Equation(id_X, pair))
    R = extend(Relations(), equation)

    @test first(substitute(g ∘ (f ∘ a), pair, id_X, R)) == a
    @test first(substitute((g ∘ f) ∘ a, pair, id_X, R)) == a
    with_identity = g ∘ (id_Y ∘ (f ∘ a))
    @test first(substitute(with_identity, pair, id_X, R)) === a
    @test first(substitute(f ∘ g, pair, id_X, R)) == f ∘ g
    @test first(substitute(g ∘ (f ∘ a), pair, id_X, Relations())) == g ∘ (f ∘ a)
    @test_throws DimensionMismatch Equation(pair, id_Y)
    @test_throws DimensionMismatch RewriteRule(pair, id_Y)

    x, x′ = Point(X, :x), Point(X, :x′)
    @test first(substitute(pair(x), pair, id_X, R)) === x
    @test first(substitute(pair(x), pair, id_X, Relations())) == pair(x)
    @test first(substitute(g(f(x)), pair, id_X, R)) === x
    @test first(substitute(g(f(x)), pair, id_X, Relations())) == g(f(x))
    y = Point(Y, :y)
    @test first(substitute(f(g(y)), pair, id_X, R)) == f(g(y))
    @test first(substitute(f(x), x, x′, extend(R, Equation(x, x′)))) == f(x′)
    @test_throws DimensionMismatch Equation(x, Point(Y, :y))
end

@testset "Relation unions and directed rewrites" begin
    X = Space(:X)
    A, B = Map(:A, X, X), Map(:B, X, X)
    p = Injective()
    assumption = Assumption(A, p)
    equation = Equation(A ∘ B, B ∘ A)
    forward = RewriteRule(A ∘ B, B ∘ A)
    reverse = RewriteRule(B ∘ A, A ∘ B)
    R₁ = Relations(; assumptions=(assumption,), equations=(equation,), rules=(forward,))
    R₂ = Relations(; assumptions=(assumption,), equations=(Equation(B ∘ A, A ∘ B),), rules=(reverse,))
    union₁, union₂ = R₁ ∪ R₂, R₂ ∪ R₁

    @test union₁ == union₂
    @test hash(union₁) == hash(union₂)
    @test union₁ ∪ R₁ == union₁
    @test union₁ ∪ Relations() == union₁
    @test length(union₁.assumptions) == length(union₁.equations) == 1
    @test Set(union₁.rules) == Set((forward, reverse))
    @test length(R₁.rules) == length(R₂.rules) == 1

    expression = A ∘ (B ∘ A)
    for R in (union₁, union₂)
        @test first(rewrite_once(expression, forward, R)) == B ∘ (A ∘ A)
        @test first(rewrite_once(expression, reverse, R)) == A ∘ (A ∘ B)
    end

    guarded = RewriteRule(A ∘ B, B ∘ A; premises=(assumption,))
    baseline = Relations(; rules=(guarded,))
    @test first(rewrite_once(expression, guarded, baseline)) == expression
    @test first(rewrite_once(expression, guarded, extend(baseline, assumption))) == B ∘ (A ∘ A)
end

@testset "Equality substitution preserves local guarantees" begin
    X = Space(:X)
    p = Injective()
    A, B, D = (Map(name, X, X; properties=(p,)) for name in (:A, :B, :D))
    C = Map(:C, X, X)
    pair = A ∘ B
    expression = D ∘ pair
    marked = Property(:marked, :standard)
    local_mark = Assumption(expression, marked)
    equation = Equation(pair, C)
    R = extend(Relations(), equation, local_mark)
    result, extended = substitute(expression, pair, C, R)
    @test result == D ∘ C
    @test satisfies(C, p, extended)
    @test satisfies(result, p, extended)
    @test satisfies(result, marked, extended)
    @test !hasprop(C, p)
    @test !satisfies(C, p, R)
    @test !satisfies(C, p)
    @test !satisfies(result, marked, R)
    @test length(R.assumptions) == 1
    @test length(extended.assumptions) == 3

    directed = RewriteRule(pair, C)
    skipped, directed_relations = rewrite_once(expression, directed, extend(Relations(), directed))
    @test skipped === expression
    @test !satisfies(C, p, directed_relations)
end

@testset "Substitution preserves required function space" begin
    X, Y, Z = Space.((:X, :Y, :Z))
    specialized = test_function_space(X, Y)
    member = Map(:member, specialized)
    ordinary = Map(:ordinary, X, Y)
    accepts_member = Map(:accepts_member, specialized, Z)
    application = accepts_member(member)
    equation = Equation(member, ordinary)
    R = extend(Relations(), equation)

    skipped, unchanged = substitute(application, member, ordinary, R)
    @test skipped === application
    @test unchanged === R
    @test first(substitute(member, member, ordinary, R)) === member

    scoped = extend(R, Assumption(ordinary, Membership(specialized)))
    rewritten, retained = substitute(application, member, ordinary, scoped)
    @test rewritten.arguments == (accepts_member, ordinary)
    @test isempty(domain_conditions(rewritten, retained))
    @test belongs(ordinary, specialized, retained)
    @test !belongs(ordinary, specialized)
    @test !belongs(ordinary, specialized, R)
    @test ordinary.space == Maps(X, Y)
end

@testset "Negative facts transfer only under equality" begin
    X = Space(:X)
    p = Property(:marked, :standard)
    negative = Not(p)
    A, B = Map(:A, X, X), Map(:B, X, X)
    fact = Assumption(A, negative)
    R = extend(Relations(), fact, Equation(A, B))
    @test Not(negative) == p
    @test condition_status(Assumption(A, p), R) === Contradicted
    @test condition_status(fact, R) === Established
    @test condition_status(Assumption(B, p), R) === Unresolved
    @test condition_status(Assumption(B, negative), R) === Unresolved

    result, transferred = substitute(A, A, B, R)
    @test result == B
    @test condition_status(Assumption(B, p), transferred) === Contradicted
    @test condition_status(Assumption(B, negative), transferred) === Established
    @test !hasprop(B, negative)
    @test !satisfies(B, negative, R)

    rewritten, scope = rewrite_once(A, RewriteRule(A, B), R)
    @test rewritten === A
    @test scope === R
    @test condition_status(Assumption(B, p), scope) === Unresolved

    plain = Map(:plain, X, X)
    allowed, retained = rewrite_once(plain, RewriteRule(plain, B), R)
    @test allowed == B
    @test retained === R
    @test condition_status(Assumption(B, p), retained) === Unresolved
end

@testset "Local positive scalar facts" begin
    @variables EC EJ α::Complex
    nonnegative = Assumption(EC, Nonnegative())
    equality = Equation(EC, EJ)
    facts = Relations(; positive=(EC, EJ, EC), assumptions=(nonnegative,), equations=(equality,))
    explicit = Relations(; assumptions=(nonnegative, Assumption(EC, Nonzero()),
                                        Assumption(EJ, Nonnegative()), Assumption(EJ, Nonzero())),
                         equations=(equality,))
    @test facts == explicit
    @test hash(facts) == hash(explicit)
    @test length(facts.assumptions) == 4
    @test Relations(; positive=()) == Relations()
    @test condition_status(Assumption(EC, Nonnegative()), facts) === Established
    @test condition_status(Assumption(EC, Nonzero()), facts) === Established
    @test condition_status(Assumption(EC, Nonnegative()), Relations()) === Unresolved
    @test condition_status(Assumption(EC, Nonzero()), Relations()) === Unresolved
    @test Relations(; positive=(2//3,)).assumptions ==
          (Assumption(2//3, Nonnegative()), Assumption(2//3, Nonzero()))

    for invalid in (0, -1//2, -0.0, Inf, NaN, false, α, 1 + im, :EC, Space(:EC), Num(0), Num(-1))
        @test_throws ArgumentError Relations(; positive=(invalid,))
    end
    @test_throws ArgumentError Relations(; positive=EC)
end

@testset "Broadcasting a shared set of scalar facts" begin
    @variables EC1 EC2 EJ1 EJ2
    facts = Relations(positive=(EC1, EC2, EJ1, EJ2))
    roots = [sqrt(EC1^2), sqrt(EC2^2)]
    @test isequal(simplify.(roots, facts), [EC1, EC2])
    @test isequal(simplify.(roots, Relations()), roots)

    E_vac = 0
    E_one = [sqrt(8EC1 * EJ1) - EC1, sqrt(8EC2 * EJ2) - EC2]
    E_two = [2 * sqrt(8EC1 * EJ1) - 3EC1, 2 * sqrt(8EC2 * EJ2) - 3EC2]
    α = simplify.(E_two - 2 * E_one .+ E_vac, facts; expand=true)
    @test isequal(α, [-EC1, -EC2])
end
