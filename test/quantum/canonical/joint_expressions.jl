@testset "Joint quantum endpoints, charges, and local actions" begin
    gain = 1
    @algebra JointCharge begin
        @operator N
        @unitary S
        @derived jump = (S + S') / 2
        @basis charge(n ∈ ℤ) begin
            @eigen N => gain * n
            @action S => charge(n + 1)
        end
    end
    q1, q2 = JointCharge(:joint_q1), JointCharge(:joint_q2)
    n1, n2 = q1.N, q2.N
    s1, s2 = q1.S, q2.S
    k1, k2 = q1.charge(2), q2.charge(3)
    one_system, both_systems, unit = Set((q1.space,)), Set((q1.space, q2.space)), Set()
    ψ = k1 * k2
    reversed = k2 * k1

    @test domain(n1) == codomain(n1) == one_system
    @test domain(k2) == unit
    @test codomain(k2) == Set((q2.space,))
    @test domain(ψ) == domain(reversed) == unit
    @test codomain(ψ) == codomain(reversed) == both_systems
    @test quantum_role(ψ) === :ket
    @test ψ.arguments == (k1, k2)
    @test reversed.arguments == (k2, k1)
    @test k1 != q2.charge(2)
    @test ψ == reversed
    @test hash(ψ) == hash(reversed)
    @test_throws MethodError k1 ⊗ k2
    @test generate_map(ψ) isa Map
    @test simplify(ψ' * ψ) == 1

    a = q1.charge(0) * q2.charge(0)
    b = q1.charge(1) * q2.charge(1)
    amplitude = 1 // 2 + (1 // 2) * im
    @test sprint(show, q1.charge(0) * amplitude * q2.charge(0)) ==
          "(1//2 + 1//2*im) * |0⟩[charge,joint_q1] * |0⟩[charge,joint_q2]"
    @test sprint(show, a * (2 // 1 + (0 // 1) * im)) == "2 * |0⟩[charge,joint_q1] * |0⟩[charge,joint_q2]"
    @test sprint(show, a') == "(|0⟩[charge,joint_q1] * |0⟩[charge,joint_q2])†"
    @test sprint(show, QExpr((0 // 1) * im)) == "0"
    transmon_sum = a + b
    @test squared_norm(transmon_sum) == simplify(transmon_sum' * transmon_sum) == 2
    phased_sum = a + (2 + im) * b
    @test squared_norm(phased_sum) == simplify(phased_sum' * phased_sum) == 6
    comparison = (1 + im) * a + (2 - im) * b
    @test simplify(comparison' * phased_sum) == 4 + 3im
    reversed_sum = q2.charge(0) * q1.charge(0) + (2 + im) * (q2.charge(1) * q1.charge(1))
    @test squared_norm(reversed_sum) == squared_norm(phased_sum)

    partial = n1 * k2
    @test partial.domain == domain(partial) == one_system
    @test partial.codomain == codomain(partial) == both_systems
    @test quantum_role(partial) === :map
    @test_throws ArgumentError squared_norm(partial)
    @test domain(simplify(partial)) == one_system
    @test codomain(simplify(partial)) == both_systems
    @test simplify(partial * k1) == 2 * ψ
    @test simplify(n1 * (k2 * k1)) == 2 * ψ

    joined = n1 * n2
    @test joined.arguments == (n1, n2)
    @test domain(joined) == codomain(joined) == both_systems
    @test domain(n2 * n1) == codomain(n2 * n1) == both_systems
    @test quantum_role(joined) === :operator
    @test joined == n2 * n1
    @test hash(joined) == hash(n2 * n1)
    @test n1 * n2 * s1 == n2 * n1 * s1
    @test n1 * n2 * s1 != n2 * s1 * n1
    @test simplify(joined * ψ) == 6 * ψ
    @test simplify((n2 * n1) * ψ) == 6 * ψ
    @test simplify(n2 * (n1 * ψ)) == 6 * ψ
    @test simplify(n1 * n1 * ψ) == 4 * ψ
    @test simplify(ψ' * n1 * n2 * ψ) == 6

    op_sum = n1 + n2
    @test domain(op_sum) == codomain(op_sum) == both_systems
    @test domain(n2 + n1) == codomain(n2 + n1) == both_systems
    @test isequal(op_sum, n2 + n1)
    @test hash(op_sum) == hash(n2 + n1)
    @test quantum_role(op_sum) === :operator
    @test simplify(op_sum * ψ) == 5 * ψ
    @test simplify((n1 + 10 * n2) * ψ) == 32 * ψ
    @test expectation(ψ, n1 + 10 * n2) == simplify(ψ' * (n1 + 10 * n2) * ψ) == 32
    @test simplify((10 * n2 + n1) * ψ) == 32 * ψ
    @test simplify((10 * n2 + n1) * reversed) == 32 * ψ
    @test simplify((n1 + n1) * ψ) == 4 * ψ
    partial_sum = simplify(op_sum * k1)
    @test domain(partial_sum) == Set((q2.space,))
    @test codomain(partial_sum) == both_systems
    @test simplify(partial_sum * k2) == 5 * ψ

    q3 = JointCharge(:joint_q3)
    k3 = q3.charge(4)
    third = k3 * k2 * k1
    @test domain(third) == unit
    @test codomain(third) == Set((q1.space, q2.space, q3.space))
    @test simplify((n2 + q3.N + n1) * third) == 9 * (k1 * k2 * k3)

    other = q2.charge(2) * q1.charge(3)
    superposition = ψ + other
    @test domain(superposition) == unit
    @test codomain(superposition) == both_systems
    @test quantum_role(superposition) === :ket
    @test simplify(ψ' * other) == 0
    @test simplify((n1 + n2) * superposition) == 5 * ψ + 5 * other
    @test quantum_role(k1 + q1.charge(3)) === :ket
    @test_throws DimensionMismatch quantum_role(k1 + k2)
    @test_throws DimensionMismatch quantum_role(k1 * q1.charge(3))
    @test_throws DimensionMismatch quantum_role(k1' * q1.charge(3)')
    @test_throws DimensionMismatch quantum_role(partial + ψ)
    @test_throws DimensionMismatch generate_map(n1) ∘ generate_map(n2)

    expected_jump = (1 // 2) * (q1.charge(3) * k2) + (1 // 2) * (q1.charge(1) * k2)
    @test simplify(q1.jump * ψ) == expected_jump
    @test simplify((q1.charge(3) * k2)' * q1.jump * ψ) == 1 // 2

    shifted = simplify(s1 * s2' * ψ)
    @test shifted == q1.charge(3) * q2.charge(2)
    @test simplify(n1 * shifted) == 3 * shifted
    @test simplify(s2 * shifted) == q1.charge(3) * q2.charge(3)
    @test simplify(n1 * s1 * ψ) == 3 * (q1.charge(3) * k2)
    @test simplify(s1 * n1 * ψ) == 2 * (q1.charge(3) * k2)

    # The repeated local action consumes a rewrite step in each summand.
    repeated_action = s1 * k1 * k2 + s1 * k1 * q2.charge(4)
    reduced_action = q1.charge(3) * k2 + q1.charge(3) * q2.charge(4)
    @test simplify(repeated_action; max_steps=6) == reduced_action
    @test_throws ArgumentError simplify(repeated_action; max_steps=5)

    @test domain(ψ') == both_systems
    @test codomain(ψ') == unit
    @test quantum_role(ψ') === :bra
    adjoint_partial = (s1 * k2)'
    @test domain(adjoint_partial) == both_systems
    @test codomain(adjoint_partial) == one_system
    @test simplify((s1 * s2)' * (s1 * s2) * ψ) == ψ

    disjoint_zero = simplify(commutator(n1, n2))
    @test quantum_role(disjoint_zero) === :operator
    @test domain(disjoint_zero) == codomain(disjoint_zero) == both_systems
    @test simplify(disjoint_zero * ψ) == simplify(0 * ψ)
    @test simplify(commutator(n1, s1) * ψ) == q1.charge(3) * k2

    overlap = k1' * k1
    @test domain(overlap) == codomain(overlap) == unit
    @test SymbolicQuantumTheory.quantum_systems(overlap) == one_system
    @test quantum_role(overlap) === :scalar
    @test simplify(overlap) == 1
    @test quantum_role(k1 * k1') === :operator
    @test domain(k1 * k1') == codomain(k1 * k1') == one_system
    @test simplify(n1 * k1) == 2 * k1

    conflicting = JointCharge(q1.space; gain=2)
    @test_throws ArgumentError n1 * conflicting.charge(2)
    @test_throws ArgumentError overlap * conflicting.charge(2)
    original_action = n1 * ψ
    overridden_state = conflicting.charge(2) * k2
    overridden_action = conflicting.N * overridden_state
    @test original_action == overridden_action
    @test hash(original_action) == hash(overridden_action)
    @test simplify(original_action) == 2 * ψ
    @test simplify(overridden_action) == 4 * ψ
    @test simplify(original_action) == 2 * ψ
    @test expectation(ψ, n1) == 2
    @test expectation(overridden_state, conflicting.N) == 4
    @test expectation(ψ, n1) == 2

    T = indexed_tensor(:left => q1.space, :right => q2.space)
    tensor_rules_local = tensor_rules(T, :left => q1.core, :right => q2.core)
    state = indexed_tensor(:left => ket_vector(k1), :right => ket_vector(k2))
    A, B = embed(generate_map(n1), T, :left), embed(generate_map(n2), T, :right)
    @test evaluate(A * B, state, tensor_rules_local) == 6 * state
    @test evaluate(A + 10 * B, state, tensor_rules_local) == 32 * state
    left_shift, right_shift = embed(generate_map(s1), T, :left), embed(generate_map(s2'), T, :right)
    @test evaluate(left_shift * right_shift, state, tensor_rules_local) ==
          indexed_tensor(:left => ket_vector(q1.charge(3)), :right => ket_vector(q2.charge(2)))
end

@testset "The scalar unit is distinct from a physical one-dimensional system" begin
    H = ComplexField()
    k = ket(:one_dimensional, H)
    A = operator(:one_dimensional, H)
    @test domain(k) == Set()
    @test codomain(k) == Set((H,))
    @test domain(A) == codomain(A) == Set((H,))
    @test domain(k' * k) == codomain(k' * k) == Set()
    @test domain(k * k') == codomain(k * k') == Set((H,))
    @test quantum_role(k' * k) === :scalar
    @test quantum_role(k * k') === :operator
end

@testset "Closed joint overlaps interpret without a local algebra" begin
    H = HilbertSpace(:joint_overlap_left; dimension=2)
    K = HilbertSpace(:joint_overlap_right; dimension=2)
    left = ket(basis_vector(H, 1))
    right = ket(basis_vector(K, 2))
    ψ = left * right
    closed = ψ' * ψ
    @test isempty(domain(closed)) && isempty(codomain(closed))
    @test SymbolicQuantumTheory.quantum_systems(closed) == Set((H, K))
    @test interpret(closed) == 1

    nonorthogonal = ket(basis_vector(H, 1) + basis_vector(H, 2))
    overlapping = ψ + im * (nonorthogonal * right)
    @test squared_norm(overlapping) == simplify(overlapping' * overlapping) == 3
    overlapping = ψ + (1 + im) * (nonorthogonal * right)
    @test squared_norm(overlapping) == simplify(overlapping' * overlapping) == 7

    unknown = ket(:unknown_overlap, H; properties=(Normalized(),))
    open_sum = ψ + unknown * right
    unresolved = squared_norm(open_sum)
    @test isequal(unresolved, simplify(open_sum' * open_sum))
    @test unresolved isa Point
    scope = extend(Relations(), Equation(interpret(left' * unknown), 1 // 2),
                   Equation(interpret(unknown' * left), 1 // 2))
    @test squared_norm(open_sum, scope) == simplify(open_sum' * open_sum, scope) == 3
    other_scope = extend(Relations(), Equation(interpret(left' * unknown), -1 // 2),
                         Equation(interpret(unknown' * left), -1 // 2))
    @test squared_norm(open_sum, other_scope) == 1
    @test isequal(squared_norm(open_sum), unresolved)
end
