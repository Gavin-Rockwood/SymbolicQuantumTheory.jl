using Symbolics: @variables

@testset "One basis action on a ket, in an overlap, and on a joint state" begin
    @algebra RuleQubit begin
        @unitary X Phase
        @operator Z
        @basis state(n ∈ 0:1) begin
            @action X => state(1 - n)
            @action Phase => im * state(n)
            @eigen Z => 1 - 2 * n
        end
    end
    q1, q2 = RuleQubit(:rule_left), RuleQubit(:rule_right)
    v, w = q1.state(0), q2.state(0)
    flipped = q1.state(1)
    expression = q1.X * v
    unbound = QExpr(generate_map(q1.X)) * QExpr(generate_map(v))

    @test simplify(expression) == simplify(unbound, q1) == flipped
    @test simplify(q1.Z * v) == v
    @test simplify(v' * q1.X * v) == 0
    @test simplify(v' * q1.Phase' * v) == -im
    @test simplify(q1.X * (v * w)) == flipped * w
    @test simplify(generate_map(expression), q1.core) == generate_map(flipped)
    @test evaluate(generate_map(q1.X), ket_vector(v), q1.core) == ket_vector(flipped)
    @test simplify(q1.X * simplify(expression)) == v

    two_flips = q1.X * q1.X * v
    @test simplify(two_flips; max_steps=2) == v
    @test_throws ArgumentError simplify(two_flips; max_steps=1)

    invalid_label = ket((2,), q1.space)
    primitive = generate_map(v)
    decorated = QExpr(Map(identity, primitive.arguments, primitive.space, primitive.signature,
                          (primitive.properties..., Normalized())))
    @test_throws ArgumentError q1.state(2)
    @test simplify(q1.X * invalid_label) == q1.X * invalid_label
    @test simplify(q1.X * decorated) == q1.X * decorated

    @variables x y
    overlap = q1.state(x)' * q1.state(y)
    @test simplify(overlap) == overlap
    scope = extend(Relations(), Equation(overlap, QExpr(1 // 4)))
    @test simplify(overlap, scope) == 1 // 4
    @test simplify(overlap) == overlap
end

@testset "Basis fallbacks and coefficient overrides preserve the instance" begin
    gain = 2
    @algebra PreparedLadder begin
        @operator N R Mix
        @basis level(n ∈ 0:1) begin
            @eigen N => gain * n
            @action R => n == 1 ? 0 : level(n + 1)
            @action Mix => level(0) + gain * level(1)
        end
    end
    original = PreparedLadder(:prepared_ladder)
    overridden = PreparedLadder(original.space; gain=3)
    initial, upper = original.level(0), original.level(1)
    original_action = original.N * upper
    overridden_action = overridden.N * overridden.level(1)

    @test original_action == overridden_action
    @test simplify(original_action) == 2 * upper
    @test simplify(overridden_action) == 3 * upper
    @test simplify(original_action) == 2 * upper
    @test_throws ArgumentError original.N * overridden.level(1)

    mixed = simplify(original.Mix * initial)
    @test mixed == initial + 2 * upper
    @test evaluate(generate_map(original.Mix), ket_vector(initial), original.core) == ket_vector(mixed)

    zero_ket = simplify(original.R * upper)
    @test quantum_role(zero_ket) === :ket
    @test codomain(zero_ket) == Set((original.space,))
    @test ket_vector(zero_ket) == zero(original.space)
end
