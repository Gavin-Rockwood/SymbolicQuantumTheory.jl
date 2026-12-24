using Symbolics: Num, @variables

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
    @test simplify(overlap) == delta(x, y)
    scope = extend(Relations(), Equation(overlap, QExpr(1)))
    @test simplify(overlap, scope) == 1
    @test simplify(overlap) == delta(x, y)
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

@testset "Formal bosonic commutators" begin
    @algebra FormalCommutatorBoson begin
        @operator a
        @commutators begin
            [a, a'] => 1
        end
    end

    for boson in (FormalCommutatorBoson, FormalCommutatorBoson(:commutator_site))
        a = boson.a
        I = operator(identitymap(boson.space))
        law = commutator(a, a')
        @test simplify(law) == I
        @test simplify(2 * law) == 2 * I
        @test simplify(law + 2 * a') == I + 2 * a'
        @test quantum_role(law) === :operator
        @test_throws ArgumentError simplify(law; max_steps=0)
        @test_throws ArgumentError generate_map(a')
        @test isempty(boson.core.products)
        cancelled = collect_coefficients(a' * a - a' * a)
        @test cancelled == QExpr(zero(Operators(boson.space)))
    end

    @algebra NormalOrderedCommutatorBoson begin
        @operator a
        @order a' a
        @basis fock(n ∈ ℕ₀) begin
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
        @commutators begin
            [a, a'] => 1
        end
    end
    normal = NormalOrderedCommutatorBoson.a
    @test simplify(normal' * normal - normal * normal') ==
          -operator(identitymap(NormalOrderedCommutatorBoson.space))
    fock = NormalOrderedCommutatorBoson.fock
    @test ket_vector(simplify(4 * normal' * normal * normal * normal * fock(0))) ==
          zero(NormalOrderedCommutatorBoson.space)
    x = normal' + normal
    vacuum_column = operator_matrix(simplify(expand(x*x*x*x)), fock; rows=[0, 2], cols=[0])
    expected = [3, 6 * sqrt(Num(2))]
    @test all(iszero, SymbolicQuantumTheory.basis_reduce.(vec(vacuum_column) .- expected))

    @algebra FormalOrderWithoutLaw begin
        @operator a
        @order a' a
    end
    bare = FormalOrderWithoutLaw.a
    @test simplify(bare * bare') == bare * bare'
    @test_throws ArgumentError generate_map(bare')

    @variables λ
    H = HilbertSpace(:conditional_oscillator)
    a = operator(:a, H)
    law = commutator(a, a')
    premise = Assumption(λ, Nonzero())
    conditional = QAlgebra{CanonicalQuantumMechanics}(H;
        commutators=(RewriteRule(law, 1; premises=(premise,)),))
    @test simplify(law, conditional) == law
    @test simplify(law, conditional, Relations(; assumptions=(premise,))) ==
          operator(identitymap(H))

    D = dense_domain(H, VectorSpace(:commutator_core, ComplexField()))
    restricted = operator(Map(:R, Hom(D, H)))
    @test_throws Union{ArgumentError,DimensionMismatch} QAlgebra{CanonicalQuantumMechanics}(H;
        commutators=([restricted, a'] => 1,))
end

@testset "Fixed commutators with operator families" begin
    label = 3
    @algebra FixedFamilyCommutators begin
        @operator A(i)
        @operator C(i)
        @operator B
        @commutators begin
            [A(1), B] => 0
            [A(label), B] => B
            commutator(A(1), C(2)) => C(2)
        end
    end

    fixed = FixedFamilyCommutators(:fixed_family_commutators)
    zero_op = QExpr(zero(Operators(fixed.space)))
    @test simplify(commutator(fixed.A(1), fixed.B)) == zero_op
    @test simplify(commutator(fixed.A(3), fixed.B)) == fixed.B
    @test simplify(commutator(fixed.A(1), fixed.C(2))) == fixed.C(2)
    other = commutator(fixed.A(2), fixed.C(1))
    @test simplify(other) == other
end
