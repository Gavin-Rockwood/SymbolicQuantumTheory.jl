@testset "Local composition and action rules across spaces" begin
    B, E, W, Z = Space.((:Base, :Total, :Input, :Output))
    π, s = Map(:π, E, B), Map(:s, B, E)
    f, g = Map(:f, W, B), Map(:g, B, Z)
    b = concrete_point(B, 2)
    e = concrete_point(E, 5)
    readout = concrete_map(abs2, E, Z)

    @algebra local_bundle begin
        @products begin
            π ∘ s => identitymap(B)
        end
        @actions begin
            s(b) => e
            π(e) => b
        end
    end
    equivalent = Algebra(; products=(π ∘ s => identitymap(B),), actions=(s(b) => e, π(e) => b))
    @test local_bundle == equivalent
    @test hash(local_bundle) == hash(equivalent)
    @test length(local_bundle.products) == 1
    @test length(local_bundle.actions) == 2
    @test simplify(π ∘ s, local_bundle) == identitymap(B)
    @test simplify(π ∘ (s ∘ f), local_bundle) == f
    @test simplify(g ∘ (π ∘ s), local_bundle) == g
    @test simplify(g ∘ (π ∘ (s ∘ f)), local_bundle) == g ∘ f

    section_projection = s ∘ π
    @test simplify(section_projection, local_bundle) === section_projection
    @test simplify(section_projection ∘ section_projection, local_bundle) == section_projection
    @test simplify(π ∘ (s ∘ f), Algebra()) == π ∘ (s ∘ f)
    @test evaluate(s, b, local_bundle) === e
    @test action(local_bundle, s, b) === e
    @test evaluate(π ∘ s, b, local_bundle) === b
    @test simplify(π(s(b)), local_bundle) === b
    @test evaluate(readout, s(b), local_bundle) == concrete_point(Z, 25)
    @test evaluate(readout ∘ s, b, local_bundle) == concrete_point(Z, 25)
    @test s(b) != e
    @test simplify(s(b), Algebra()) == s(b)

    score = Map(:score, B, ComplexField())
    numeric = Algebra(; actions=(score(b) => 1,))
    @test evaluate(score, b, numeric) == 1
    @test simplify(score(b), numeric) == 1
    counter_scope = Algebra(; actions=(score(b) => 2,))
    @test evaluate(score, b, counter_scope) == 2
    @test evaluate(score, b, numeric) == 1
    real_score = Map(:real_score, B, RealField())
    @test_throws DimensionMismatch Algebra(; actions=(real_score(b) => im,))

    family = Map(:family, B, Maps(W, B))
    map_valued = Algebra(; actions=(family(b) => f,))
    @test evaluate(family, b, map_valued) === f
    @test simplify(family(b), map_valued) === f

    joint = Map(:joint, B × E, B)
    pair = productpoint(b, e)
    pair_rules = Algebra(; actions=(joint(pair) => b,))
    @test evaluate(joint, pair, pair_rules) === b
    @test evaluate(joint, (b, e), pair_rules) === b

    B₂, E₂ = Space.((:SecondBase, :SecondTotal))
    π₂ = Map(:π₂, E₂, B₂)
    Φ = Map(:Φ, E, E₂)
    base_map = Map(:base_map, B, B₂)
    square = Algebra(; products=(π₂ ∘ Φ => base_map ∘ π,), actions=(π(e) => b,))
    @test simplify(π₂ ∘ Φ, square) == base_map ∘ π
    @test evaluate(π₂ ∘ Φ, e, square) == base_map(b)
    @test simplify(π₂ ∘ Φ, Algebra()) == π₂ ∘ Φ
end

@testset "Rule validation, premises and pending domains" begin
    V, W = Space.((:V, :W))
    X, Y = Map(:X, V, V), Map(:Y, V, V)
    v, w = Point(V, :v), Point(V, :w)
    uneven = Map(:uneven, V, W)
    @test_throws DimensionMismatch Algebra(; products=(X ∘ X => uneven,))
    @test_throws DimensionMismatch Algebra(; actions=(X(v) => Point(W, :outside),))
    @test_throws ArgumentError Algebra(; products=(v => w,))
    @test_throws ArgumentError Algebra(; actions=(v => w,))

    square = X ∘ X
    premise = Assumption(X, Injective())
    rule = RewriteRule(square, identitymap(V); premises=(premise,))
    conditional = Algebra(; products=(rule,))
    @test simplify(square, conditional) === square
    scope = extend(Relations(), premise)
    @test simplify(square, conditional, scope) == identitymap(V)
    @test !hasprop(X, Injective())
    @test simplify(square, conditional) === square

    foreign = Point(W, :foreign)
    pending = X(foreign)
    condition = Assumption(foreign, Membership(V))
    guarded = Algebra(; actions=(pending => w,))
    @test domain_conditions(pending) == (condition,)
    @test simplify(pending, guarded) === pending
    @test evaluate(X, foreign, guarded) == pending
    allowed = extend(Relations(), condition)
    @test simplify(pending, guarded, allowed) === w
    @test evaluate(X, foreign, guarded, allowed) === w
    @test domain_conditions(pending) == (condition,)
    rejected = extend(Relations(), Assumption(foreign, Not(Membership(V))))
    @test_throws ArgumentError evaluate(X, foreign, guarded, rejected)
end

@testset "Rewrite order, cycles and step limits" begin
    V = Space(:V)
    X, Y, Z = (Map(name, V, V) for name in (:X, :Y, :Z))
    x, y, z = (Point(V, name) for name in (:x, :y, :z))
    original, alternative = X ∘ Y, Y ∘ X
    product_cycle = Algebra(; products=(original => alternative, alternative => original))
    @test_throws ArgumentError simplify(original, product_cycle)

    action_cycle = Algebra(; actions=(X(x) => Y(x), Y(x) => X(x)))
    @test_throws ArgumentError simplify(X(x), action_cycle)
    chain = Algebra(; actions=(X(x) => Y(x), Y(x) => z))
    @test simplify(X(x), chain) === z
    @test_throws ArgumentError simplify(X(x), chain; max_steps=1)
    scoped = Algebra(; actions=(X(x) => y, Y(y) => z))
    @test evaluate(Y ∘ X, x, scoped) === z
    @test evaluate(Z ∘ Y ∘ X, x, scoped) == Z(z)

    ordered = Algebra(; products=(X ∘ Y => Z,),
                      actions=(Y(x) => y, X(y) => z, Z(x) => x))
    @test evaluate(X ∘ Y, x, ordered) === x
    @test simplify(X(Y(x)), ordered) === x
    direct = Algebra(; actions=((X ∘ Y)(x) => z, Y(x) => y, X(y) => x))
    @test evaluate(X ∘ Y, x, direct) === z
    @test evaluate(X, Y(x), direct) === z
    @test simplify(X(Y(x)), direct) === z
    @test evaluate(X ∘ Y, x, Algebra(; actions=(Y(x) => y, X(y) => x))) === x
end

@testset "The same operator name acts differently in independent spaces" begin
    F = ComplexField()
    Hhalf = VectorSpace(:SpinHalf, F)
    Hone = VectorSpace(:SpinOne, F)
    lower, upper = Point(Hhalf, :lower), Point(Hhalf, :upper)
    low, middle, high = (Point(Hone, name) for name in (:low, :middle, :high))
    half_raising = Map(:Jplus, End(Hhalf))
    one_raising = Map(:Jplus, End(Hone))

    @algebra half_rules Hhalf begin
        @actions begin
            half_raising(lower) => upper
            half_raising(upper) => zero(Hhalf)
        end
    end
    one_rules = Algebra(Hone; actions=(one_raising(low) => (1 + im) * middle,
                                       one_raising(middle) => (1 - im) * high,
                                       one_raising(high) => zero(Hone)))

    @test evaluate(half_raising ∘ half_raising, lower, half_rules) == zero(Hhalf)
    @test evaluate(half_raising ∘ half_raising, upper, half_rules) == zero(Hhalf)
    @test action(one_rules, one_raising ∘ one_raising, low) == 2 * high
    @test evaluate(one_raising ∘ one_raising, low) != 2 * high
    @test_throws DimensionMismatch evaluate(one_raising ∘ one_raising, low, half_rules)
    @test one_raising != half_raising
end

@testset "Parameterized actions match each application locally" begin
    V, W = Space.((:Values, :Output))
    f, unrelated = Map(:f, V, V), Map(:unrelated, V, V)
    readout = Map(:readout, V, W)
    x = concrete_point(V, 2)
    y = concrete_point(V, 7)
    named = Point(V, :n)

    match_input = value -> begin
        value isa Point && value.method === evaluate || return nothing
        applied, input = value.arguments
        applied == f && input isa Point && input.method === concrete_point || return nothing
        return input.arguments
    end
    increase = ParametricRule(match_input, n -> concrete_point(V, n + 1))
    rules = Algebra(V; actions=(increase,))

    @test SymbolicQuantumTheory.instantiate_rule(increase, f(x)) == (f(x) => concrete_point(V, 3))
    @test SymbolicQuantumTheory.instantiate_rule(increase, unrelated(x)) === nothing
    @test evaluate(f, x, rules) == concrete_point(V, 3)
    @test evaluate(f, y, rules) == concrete_point(V, 8)
    @test evaluate(f, named, rules) == f(named)
    @test evaluate(unrelated, x, rules) == unrelated(x)
    @test simplify(readout(f(x)), Algebra(; actions=(increase,))) == readout(concrete_point(V, 3))
    @test_throws ArgumentError evaluate(f, x, rules; max_steps=0)

    undecided = ParametricRule(match_input, n -> nothing)
    incompatible = ParametricRule(match_input, n -> concrete_point(W, n))
    @test evaluate(f, x, Algebra(V; actions=(undecided, incompatible))) == f(x)

    foreign = concrete_point(W, 2)
    requirement = Assumption(foreign, Membership(V))
    pending = f(foreign)
    @test simplify(pending, rules) == pending
    @test simplify(pending, rules, extend(Relations(), requirement)) == concrete_point(V, 3)
    wrong_bindings = ParametricRule(value -> 1, identity)
    @test_throws ArgumentError SymbolicQuantumTheory.instantiate_rule(wrong_bindings, f(x))
end

@testset "Parameterized products preserve endpoints and composition grouping" begin
    V, W = Space.((:V, :W))
    a, b, c, d = (Map(name, V, V) for name in (:a, :b, :c, :d))
    other_target = Map(:other, V, W)

    repeated = ParametricRule(
        value -> begin
            value isa Map && value.method === (∘) || return nothing
            ordered = factors(value)
            length(ordered) == 2 && first(ordered) == last(ordered) || return nothing
            return (first(ordered),)
        end,
        identity,
    )
    rules = Algebra(V; products=(repeated,))
    @test simplify(a ∘ a, rules) === a
    @test simplify(a ∘ (a ∘ c), rules) == a ∘ c
    @test simplify((c ∘ a) ∘ (a ∘ d), rules) == (c ∘ a) ∘ d
    @test simplify(a ∘ b, rules) == a ∘ b

    wrong_result = ParametricRule(value -> value == a ? () : nothing, () -> other_target)
    @test simplify(a, Algebra(; products=(wrong_result,))) === a
    cycle = ParametricRule(value -> value == a ? (b,) : value == b ? (a,) : nothing, identity)
    @test_throws ArgumentError simplify(a, Algebra(; products=(cycle,)))
end

@testset "Reuse a rule-only declaration with new inputs" begin
    B, E = Space.((:Base, :Total))
    π, s = Map(:π, E, B), Map(:s, B, E)
    b, e = Point(B, :b), Point(E, :e)
    @algebra bundle begin
        @products π ∘ s => identitymap(B)
        @actions begin
            s(b) => e
            π(e) => b
        end
    end
    direct = Algebra(; products=(π ∘ s => identitymap(B),), actions=(s(b) => e, π(e) => b))
    @test bundle isa Algebra
    @test bundle == direct == bundle()
    @test hash(bundle) == hash(direct)
    @test direct() === direct
    @test_throws ArgumentError direct(; B)

    B₂, E₂ = Space.((:SecondBase, :SecondTotal))
    π₂, s₂ = Map(:π, E₂, B₂), Map(:s, B₂, E₂)
    b₂, e₂ = Point(B₂, :b), Point(E₂, :e)
    second = bundle(; B=B₂, π=π₂, s=s₂, b=b₂, e=e₂)
    @test second == second()
    @test simplify(π₂ ∘ s₂, second) == identitymap(B₂)
    @test evaluate(s₂, b₂, second) == e₂
    @test evaluate(π₂, e₂, second) == b₂
    @test evaluate(s₂, b₂, bundle) == s₂(b₂)
    @test evaluate(s, b, bundle) == e

    @test_throws ArgumentError bundle(; Bmissing=B₂)
    @test_throws ArgumentError bundle(; identitymap=identity)
    @test_throws DimensionMismatch bundle(; B=B₂)
    @test_throws DimensionMismatch bundle(; e=e₂)
    B, π, s, b, e = B₂, π₂, s₂, b₂, e₂
    @test bundle() == direct
    @test bundle(; B, π, s, b, e) == second
end

@testset "A rule-only declaration can replace its explicit space" begin
    V, W = Space.((:V, :W))
    f, g = Map(:f, V, V), Map(:g, W, W)
    x, y = Point(V, :x), Point(V, :y)
    x₂, y₂ = Point(W, :x), Point(W, :y)
    @algebra scoped V begin
        @actions begin
            let input = x
                f(input) => y
            end
        end
    end
    @test scoped.space == V
    @test evaluate(f, x, scoped) == y
    clone = scoped(; V=W, f=g, x=x₂, y=y₂)
    @test clone.space == W
    @test evaluate(g, x₂, clone) == y₂
    @test_throws ArgumentError scoped(; input=x₂)
    @test_throws DimensionMismatch scoped(; V=W)
    @test evaluate(f, x, scoped) == y
end
