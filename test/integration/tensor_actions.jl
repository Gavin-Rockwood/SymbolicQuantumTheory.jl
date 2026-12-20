using Symbolics: @variables

@testset "Core tensor rules remain local to their factors" begin
    F = RealField()
    V, W = VectorSpace(:V, F), VectorSpace(:W, F)
    v, v′, w = Point(V, :v), Point(V, :v′), Point(W, :w)
    A, B = Map(:same_name, End(V)), Map(:same_name, End(W))
    T = V ⊗ W
    point = v ⊗ w
    rule1 = Algebra(V; products=(A ∘ A => identitymap(V),), actions=(A(v) => v′, A(v′) => v))
    rule2 = Algebra(W; actions=(B(w) => 3 * w,))
    rules = tensor_rules(T, rule1, rule2)
    local_A, local_B = embed(A, T, 1), embed(B, T, 2)
    @test simplify(local_A ∘ local_A, rules) == identitymap(T)
    @test evaluate(local_A ∘ local_B, point, rules) == 3 * (v′ ⊗ w)
    @test evaluate(local_B ∘ local_A, point, rules) == 3 * (v′ ⊗ w)
    @test evaluate(local_A ∘ local_B, point + (v′ ⊗ w), rules) ==
          3 * (v′ ⊗ w) + 3 * (v ⊗ w)
    @test evaluate(A ⊗ B, point, tensor_rules(T, rule1, Algebra(W))) == v′ ⊗ B(w)
    @test_throws DimensionMismatch tensor_rules(T, rule2, rule1)
    @test_throws ArgumentError tensor_rules(T, rule1)
    @test_throws ArgumentError evaluate(local_A ∘ local_B, point, rules; max_steps=1)

    repeated = V ⊗ V
    copies = v ⊗ v
    first_copy = Algebra(V; actions=(A(v) => 2 * v,))
    second_copy = Algebra(V; actions=(A(v) => 3 * v,))
    independent = tensor_rules(repeated, first_copy, second_copy)
    @test evaluate(embed(A, repeated, 1), copies, independent) == 2 * copies
    @test evaluate(embed(A, repeated, 2), copies, independent) == 3 * copies

    condition_A = Assumption(A, Property(:enabled))
    condition_B = Assumption(B, Property(:enabled))
    guarded1 = Algebra(; actions=(RewriteRule(A(v), v′; premises=(condition_A,)),))
    guarded2 = Algebra(; actions=(RewriteRule(B(w), zero(W); premises=(condition_B,)),))
    guarded = tensor_rules(T, guarded1, guarded2)
    first_only = extend(Relations(), condition_A)
    @test evaluate(A ⊗ B, point, guarded, first_only) == v′ ⊗ B(w)
    @test evaluate(A ⊗ B, point, guarded) == A(v) ⊗ B(w)
    both = extend(first_only, condition_B)
    @test evaluate(A ⊗ B, point, guarded, both) == zero(T)
    @test !hasprop(A, condition_A.property)

    foreign = Point(W, :foreign)
    pending = A(foreign) ⊗ w
    membership = Assumption(foreign, Membership(V))
    @test membership in domain_conditions(pending)
    @test membership in domain_conditions(evaluate(local_B, pending, rules))
    @test isempty(domain_conditions(pending, extend(Relations(), membership)))

    C = Map(:C, End(V))
    cycle = Algebra(V; actions=(A(v) => C(v), C(v) => A(v)))
    @test_throws ArgumentError evaluate(A ⊗ B, point, tensor_rules(T, cycle, rule2))
end

@testset "Independent transmons act through core tensor rules" begin
    gain = 1
    @algebra Charge begin
        @operator N
        @unitary S
        @basis charge(n ∈ ℤ) begin
            @eigen N => gain * n
            @action S => charge(n + 1)
        end
    end
    q1, q2 = Charge(:tensor_q1), Charge(:tensor_q2)
    n1, n2 = generate_map(q1.N), generate_map(q2.N)
    s1, s2dag = generate_map(q1.S), generate_map(q2.S')
    x, y = ket_vector(q1.charge(2)), ket_vector(q2.charge(3))
    T = q1.space ⊗ q2.space
    rules = tensor_rules(T, q1.core, q2.core)
    v = x ⊗ y
    A, B = embed(n1, T, 1), embed(n2, T, 2)
    L, R = embed(s1, T, 1), embed(s2dag, T, 2)
    @test simplify(A * B, rules) == simplify(n1 ⊗ n2, rules)
    @test evaluate(A * B, v, rules) == 6 * v
    @test evaluate(B * A, v, rules) == 6 * v

    raised = ket_vector(q1.charge(3))
    lowered = ket_vector(q2.charge(2))
    @test evaluate(L * R, v, rules) == raised ⊗ lowered
    @test evaluate(A * L, v, rules) == 3 * (raised ⊗ y)
    @test evaluate(L * A, v, rules) == 2 * (raised ⊗ y)
    @test evaluate(A * B, v + (raised ⊗ lowered), rules) ==
          6 * v + 6 * (raised ⊗ lowered)
    @test evaluate(A * B, ket_vector(q1.charge(0)) ⊗ y, rules) == zero(T)

    @variables n
    symbolic = ket_vector(q1.charge(n)) ⊗ y
    @test evaluate(A * B, symbolic, rules) == (3n) * symbolic

    wide = Charge(:wide; gain=2)
    narrow = Charge(:narrow; gain=5)
    W = wide.space ⊗ narrow.space
    both_rules = tensor_rules(W, wide.core, narrow.core)
    vector = ket_vector(wide.charge(2)) ⊗ ket_vector(narrow.charge(3))
    both = generate_map(wide.N) ⊗ generate_map(narrow.N)
    @test evaluate(both, vector, both_rules) == 60 * vector

    indexed = indexed_tensor(:left => q1.space, :right => q2.space)
    reversed = indexed_tensor(:right => q2.space, :left => q1.space)
    assigned = indexed_tensor(:left => x, :right => y)
    reversed_assignment = indexed_tensor(:right => y, :left => x)
    left = embed(n1, indexed, :left)
    right = embed(n2, reversed, :right)
    left_rules = tensor_rules(indexed, :left => q1.core, :right => q2.core)
    right_rules = tensor_rules(reversed, :right => q2.core, :left => q1.core)
    weighted = left + 10 * right
    reversed_weighted = 10 * right + left
    @test domain(weighted) == domain(reversed_weighted) == indexed
    @test evaluate(weighted, assigned, left_rules) == 32 * assigned
    @test_throws DimensionMismatch evaluate(weighted, indexed_tensor(:left => x), left_rules)
    @test evaluate(reversed_weighted, reversed_assignment, right_rules) == 32 * assigned
    swapped_values = indexed_tensor(:left => ket_vector(q1.charge(3)),
                                    :right => ket_vector(q2.charge(2)))
    @test evaluate(weighted, swapped_values, right_rules) == 23 * swapped_values
    @test simplify(left * right - right * left, left_rules) == zero(End(indexed))
    @test_throws ArgumentError tensor_rules(indexed, :left => q1.core, :left => q2.core)
end

@testset "Local tensor actions on sums and signed inputs" begin
    F = RealField()
    V, W = VectorSpace(:Vsum, F), VectorSpace(:Wsum, F)
    v, u, w = Point(V, :v), Point(V, :u), Point(W, :w)
    A, B = Map(:A, End(V)), Map(:B, End(W))
    rules = tensor_rules(V ⊗ W, Algebra(; actions=(A(v) => 2 * v,)),
                         Algebra(; actions=(B(w) => 3 * w,)))
    map = A ⊗ B
    pure = v ⊗ w
    @test evaluate(map, (v + u) ⊗ w, rules) == 6 * pure + 3 * (A(u) ⊗ w)
    @test evaluate(map, -pure, rules) == -(6 * pure)
    @test evaluate(map, 2 * pure, rules) == 12 * pure
end
