import Symbolics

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
    @test sprint(show, a') == "⟨0|[charge,joint_q2] * ⟨0|[charge,joint_q1]"
    @test sprint(show, adjoint(a; auto=false)) == "(|0⟩[charge,joint_q1] * |0⟩[charge,joint_q2])†"
    @test sprint(show, QExpr((0 // 1) * im)) == "0"
    transmon_sum = a + b
    @test squared_norm(transmon_sum) == simplify(transmon_sum' * transmon_sum) == 2
    phased_sum = a + (2 + im) * b
    @test squared_norm(phased_sum) == simplify(phased_sum' * phased_sum) == 6
    comparison = (1 + im) * a + (2 - im) * b
    @test simplify(comparison' * phased_sum) == 4 + 3im
    reversed_sum = q2.charge(0) * q1.charge(0) + (2 + im) * (q2.charge(1) * q1.charge(1))
    @test squared_norm(reversed_sum) == squared_norm(phased_sum)

    @test_throws DimensionMismatch n1 * k2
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
    n3 = JointCharge(:joint_q3).N
    mixed = joined + s1 + n3 + 2 + 3
    interleaved = n3 + joined + 2 + s1 + 3
    @test isequal(mixed, interleaved)
    @test hash(mixed) == hash(interleaved)
    @test Dict(mixed => :found)[interleaved] === :found
    @test !isequal(mixed, n3 + s1 + 2 + joined + 3)
    @test !isequal(mixed, n3 + joined + 3 + s1 + 2)
    raw = generate_map(n1)
    raw_identity = identitymap(domain(raw))
    for equivalent in (QExpr(raw), QExpr(raw_identity ∘ raw ∘ raw_identity))
        @test isequal(n1, equivalent)
        @test hash(n1) == hash(equivalent)
        @test Dict(n1^3 => :named)[equivalent^3] === :named
    end
    id_chain = QExpr(raw_identity ∘ raw_identity)
    @test isequal(q1.I, id_chain)
    @test hash(q1.I) == hash(id_chain)
    @test Dict(q1.I => :unit)[id_chain] === :unit
    @test quantum_role(op_sum) === :operator
    @test simplify(op_sum * ψ) == 5 * ψ
    @test simplify((n1 + 10 * n2) * ψ) == 32 * ψ
    @test expectation(ψ, n1 + 10 * n2) == simplify(ψ' * (n1 + 10 * n2) * ψ) == 32
    @test simplify((10 * n2 + n1) * ψ) == 32 * ψ
    @test simplify((10 * n2 + n1) * reversed) == 32 * ψ
    @test simplify((n1 + n1) * ψ) == 4 * ψ
    @test_throws DimensionMismatch op_sum * k1
    @test_throws DimensionMismatch k1' * op_sum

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
    @test_throws DimensionMismatch quantum_role(n1 + ψ)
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
    @test_throws DimensionMismatch k2' * s1'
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

@testset "Complete joint Fock actions and matrix elements" begin
    gain = 1
    @algebra JointBoson begin
        @operator a
        @operator D(α) :unitary
        @derived N = a'*a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => gain*n
            @action a => sqrt(n)*fock(n-1)
            @action a' => sqrt(n+1)*fock(n+1)
        end
        @commutators begin
            [a, a'] => 1
        end
        @order a' a
        @eigenfamily coherent(β ∈ ℂ) begin
            @normalized
            @eigen a => β
            @action D(α) => exp((α * conj(β) - conj(α) * β) / 2) * coherent(α + β)
        end
        @identity coherent(0) == fock(0)
    end
    b1, b2, b3 = JointBoson(:joint_b1), JointBoson(:joint_b2), JointBoson(:joint_b3)
    p = b1.fock(1)*b2.fock(0)
    r = b2.fock(0)*b1.fock(1)
    q = b1.fock(0)*b2.fock(1)
    h = b1.N + b2.N
    @test p == r
    @test simplify(r' * h * r) == 1
    @test simplify(p' * b1.N * p) + simplify(p' * b2.N * p) == 1
    @test simplify(p' * h * p) == 1
    @test simplify(p' * b1.N * p + p' * b2.N * p) == 1
    vacuum = b1.fock(0)*b2.fock(0)
    excited_energy, vacuum_energy = p' * h * p, vacuum' * h * vacuum
    @test simplify(excited_energy - vacuum_energy) == 1
    @test simplify(vacuum_energy - excited_energy) == -1
    @test simplify(-excited_energy) == -1
    @test_throws ArgumentError simplify(excited_energy - vacuum_energy; max_steps=1)
    Symbolics.@variables EC EJ
    ratio = 2EC / EJ
    frequency = 2EC/sqrt(ratio) + EJ*sqrt(ratio)
    positive = Relations(; assumptions=(Assumption(EC, Nonnegative()), Assumption(EC, Nonzero()),
                                       Assumption(EJ, Nonnegative()), Assumption(EJ, Nonzero())))
    @test isequal(simplify(vacuum_energy - frequency*excited_energy, positive), -sqrt(8EC*EJ))
    @test simplify((2*p') * (3*b2.N - b1.N) * ((1 // 3)*p)) == -2 // 3
    @test_throws DimensionMismatch h * b1.fock(1)
    @test_throws DimensionMismatch b1.fock(1)' * h * p
    @test_throws ArgumentError generate_map(b1.a')

    for state in (p, r, b1.fock(2)*b2.fock(1), b2.fock(1)*b1.fock(2))
        expected = state == p ? 1 : 3
        for H in (h, b2.N + b1.N)
            @test simplify(H * state) == (expected == 1 ? state : expected*state)
            @test simplify(state' * H * state) == expected
            @test simplify(adjoint(state; auto=false) * H * state) == expected
            @test expectation(state, H) == expected
            @test simplify(state' * H * state) == expected
        end
    end
    @test_throws ArgumentError simplify(p' * h * p; max_steps=1)
    @test simplify(b1.a*b1.a'*(b1.fock(0)*b2.fock(1))) == q
    @test simplify(b1.a'*b1.a*(b1.fock(0)*b2.fock(1))) == simplify(0*q)

    exchange = b1.a'*b2.a + b2.a'*b1.a
    @test simplify(exchange*p) == q
    @test simplify(q'*exchange*p) == 1
    @test expectation(p, exchange) == expectation(q, exchange) == 0
    @test expectation(p+q, exchange) == 2
    @test expectation(p+im*q, exchange) == 0
    @test expectation(p+(1+im)*q, exchange) == 2
    @test expectation(p+im*q, exchange, h) == 2
    @test expectation(p, b1.N) == 1
    overridden = JointBoson(b1.space; gain=2)
    other_p = overridden.fock(1)*b2.fock(0)
    @test expectation(other_p, overridden.N + b2.N) == 2
    @test expectation(p, h) == 1

    unknown = ket(:unknown_spectator, b2.space; properties=(Normalized(),))
    left = b1.fock(1)*unknown
    overlap = unknown'*b2.fock(0)
    spectator_result = simplify(left' * h * p)
    @test (spectator_result isa QExpr ? interpret(spectator_result) : spectator_result) ==
          interpret(overlap)
    relations = extend(Relations(), Equation(interpret(overlap), 1 // 3))
    @test simplify(left' * h * p, relations) == 1 // 3

    Symbolics.@variables formal_denominator
    weight = guarded_divide(formal_denominator, formal_denominator)
    guarded_matrix_element = weight*(p' * h * p)
    guarded_result = simplify(guarded_matrix_element)
    pending_nonzero = Assumption(formal_denominator, Nonzero())
    @test guarded_result == guarded_matrix_element ||
          Set(domain_conditions(guarded_result)) == Set((pending_nonzero,))
    nonzero = Relations(; assumptions=(pending_nonzero,))
    @test simplify(guarded_matrix_element, nonzero) == 1

    @test_throws ArgumentError other_p' * (p + q)

    modes = (b1, b2, b3)
    ω, κ = (3, 5, 7), (-1 // 2, 2 // 3, -3 // 4)
    quartic = sum(ω[i]*mode.N + κ[i]*mode.a'^2*mode.a^2
                  for (i, mode) in enumerate(modes))
    mixed = (1 // 5)*b1.N*b2.N
    permutations = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
    for occupations in ((0, 0, 0), (1, 0, 0), (2, 1, 0), (0, 1, 2)), permutation in permutations
        kets = map((mode, n) -> mode.fock(n), modes, occupations)
        state = prod(kets[i] for i in permutation)
        expected = sum(ω[i]*n + κ[i]*n*(n-1) for (i, n) in enumerate(occupations))
        expected += occupations[1]*occupations[2] // 5
        @test expectation(state, quartic + mixed) == expected
        if all(iszero, occupations)
            vacuum = simplify((quartic + mixed)*state)
            @test vacuum == simplify(0*state)
            @test domain(vacuum) == domain(state)
            @test codomain(vacuum) == codomain(state)
        end
    end
    @testset "Three-mode quartic transitions with mixed couplings" begin
        state(n1, n2, nc) = b1.fock(n1) * b2.fock(n2) * b3.fock(nc)
        bare_frequency = frequency - EC
        local_energy = 3b1.N + 5b2.N + bare_frequency * b3.N - (EC / 2) * b3.a'^2 * b3.a^2
        exchange = b1.a' * b3.a + b3.a' * b1.a
        pair = b2.a' * b3.a' + b2.a * b3.a
        H5 = local_energy + (1 // 3) * exchange - (2 // 5) * pair

        vacuum, excited = state(0, 0, 0), state(0, 0, 1)
        transition = excited' * H5 * excited - vacuum' * H5 * vacuum
        counts = SymbolicQuantumTheory.SimplificationCounters()
        contracted = SymbolicQuantumTheory.simplify_quantum_scheduled(
            transition, transition.algebra, positive, 1000; counters=counts)
        @test isequal(contracted, sqrt(8EC * EJ) - EC)
        @test counts.branch_count > 0
        twice_excited = state(0, 0, 2)
        @test isequal(simplify(twice_excited' * H5 * twice_excited, positive),
                      sqrt(32EC * EJ) - 3EC)
        @test simplify(state(1, 0, 0)' * H5 * excited, positive) == 1 // 3
        @test simplify(state(0, 1, 1)' * H5 * vacuum, positive) == -2 // 5
        @test simplify(state(1, 1, 0)' * H5 * vacuum, positive) == 0

        # The composite number eigenrule takes precedence over the ladder actions.
        overridden_coupler = JointBoson(b3.space; gain=2)
        overridden_state = b1.fock(0) * b2.fock(0) * overridden_coupler.fock(2)
        number_sum = b1.N + b2.N + overridden_coupler.N
        @test simplify(overridden_state' * number_sum * overridden_state) == 4
    end
    polynomial = h*h*h*h
    @test length(terms(simplify(polynomial))) == 1
end

@testset "Product basis amplitudes of dressed states" begin
    @algebra AmplitudeBoson begin
        @operator a
        @derived N = a' * a
        @commutators begin
            [a, a'] => 1
        end
        @order a' a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n-1)
            @action a' => sqrt(n+1) * fock(n+1)
        end
    end
    b1, b2, b3 = AmplitudeBoson(:b1), AmplitudeBoson(:b2), AmplitudeBoson(:c)
    p, r = b1.fock(1)*b2.fock(0), b2.fock(0)*b1.fock(1)
    q, vacuum = b1.fock(0)*b2.fock(1), b1.fock(0)*b2.fock(0)

    # The coupler can appear anywhere in a product. Contributions to
    # a single row can occur at more than one perturbative degree.
    c0, c1 = b3.fock(0), b3.fock(1)
    rows = (p*c0, c0*q, vacuum*c1, vacuum*c0)
    z = (2 + im) // 5
    root = Symbolics.Num(Symbolics.term(sqrt, 2))
    states = (rows[1] + z * (q*c0 - 2 * (c0*r)), c1*vacuum - root * rows[1])
    amplitudes = [numerical(simplify(row' * φ)) for row in rows, φ in states]
    @test amplitudes ≈ [1-2z -sqrt(2); z 0; 0 1; 0 0]
    @test simplify((z * rows[1])' * states[1]) == conj(z) * (1-2z)
    @test simplify(adjoint(rows[2]; auto=false) * states[1]) == z
    @test simplify(rows[1]' * (rows[1] - c0*r)) == 0
    @test simplify(rows[3]' * (b1.fock(0) + b1.fock(1)) *
                   (2*b2.fock(0) - b2.fock(1)) * c1) == 2

    Symbolics.@variables λ
    φ = rows[1] + λ * (3 * rows[2] + λ * (2 * rows[1] - rows[3]))
    entry = rows[1]' * φ
    counts = SymbolicQuantumTheory.SimplificationCounters()
    observed = SymbolicQuantumTheory.simplify_quantum_scheduled(
        entry, entry.algebra, Relations(), 1000; counters=counts)
    @test counts.branch_count > 0
    @test iszero(simplify(observed - (1 + 2λ^2); expand=true))

    @test simplify(z * rows[1]' * states[1]) == z * (1-2z)
    mixed = z * c0 * r - b2.fock(1) * c0 * b1.fock(0)
    @test simplify(mixed' * states[1]) == conj(z) * (1-2z) - z
    @test simplify(states[1]' * mixed) == z * conj(1-2z) - conj(z)
    @test numerical(simplify(rows[1]' * states[2])) ≈ -sqrt(2)
    @test iszero(simplify(rows[4]' * states[2]))
    @test_throws ArgumentError simplify(entry; max_steps=1)

    # These probes inspect a declined contraction before scheduler fallback.
    function declined_contraction(expr)
        exhausted, spent = Ref(false), Ref(0)
        result = SymbolicQuantumTheory.contract_quantum_expression(
            expr, expr.algebra, Relations(), 1000; exhausted, spent)
        return result === nothing && !exhausted[] && iszero(spent[])
    end
    @test declined_contraction(rows[1]' * (1e300 * (1e300 * rows[1]) + rows[2]))
    @test declined_contraction(rows[1]' * (p + rows[2]))

    # The same local inner product can leave either or both ends open.
    x, u, y = b1.fock(0), b1.fock(1), b1.fock(2)
    v = z * u
    for (expr, expected) in ((u' * v, z), (x * u' * v, z * x),
                             (u' * v * y', z * y'), (x * u' * v * y', z * x * y'))
        @test simplify(expr) == expected
    end
    tiny = 1 // typemax(Int)
    scaled = (tiny * x) * u' * (tiny * u)
    @test simplify(scaled) == Symbolics.Num(big(tiny)^2) * x

    # Contracting only the first mode leaves the second mode open.
    partial = b1.fock(1)' * (p + q)
    for (expr, expected) in ((partial, b2.fock(0)), (partial', b2.fock(0)'),
                             (partial * b2.fock(1)', b2.fock(0) * b2.fock(1)'))
        @test simplify(expr) == expected
    end
    for weight in (-1, z)
        projection = c0' * (weight * rows[1])
        @test simplify(projection) == weight * p
    end
    @test simplify(b2.a * simplify(partial)) == simplify(0 * b2.fock(0))
    zero_ket = b1.fock(2)' * (p + q)
    @test simplify(zero_ket) == simplify(0 * b2.fock(0))
    @test codomain(simplify(zero_ket)) == Set((b2.space,))
    open_operator = b1.N + b2.N
    @test declined_contraction(open_operator)
    @test simplify(open_operator) == open_operator

    # Unresolved overlaps and guarded weights must retain their evidence.
    unknown = ket(:other, b2.space; properties=(Normalized(),))
    left = b1.fock(1) * unknown
    relations = extend(Relations(), Equation(interpret(unknown' * b2.fock(0)), 1 // 3))
    @test simplify(left' * (p + q), relations) == 1 // 3
    @test !(simplify(left' * (p + q)) isa Number)
    weight = guarded_divide(λ, λ)
    pending_nonzero = Assumption(λ, Nonzero())
    nonzero = Relations(; assumptions=(pending_nonzero,))
    guarded = p' * (weight * q + p)
    @test declined_contraction(guarded)
    @test pending_nonzero in domain_conditions(simplify(guarded))
    @test simplify(guarded, nonzero) == 1
end

@testset "Complete joint actions retain unresolved conditions" begin
    @algebra GuardedJointMode begin
        @operator N A
        @basis state(n ∈ 0:1) begin
            @eigen N => n
            @action A => (1-n)*state(1-n)
        end
    end
    a, b = GuardedJointMode(:guarded_a), GuardedJointMode(:guarded_b)
    state = a.state(0)*b.state(0)
    @test simplify((a.A + b.N)*state) == a.state(1)*b.state(0)

    D = dense_domain(a.space, VectorSpace(:joint_action_core, ComplexField()))
    R = operator(Map(:restricted_action, Hom(D, a.space)))
    word = R*state + b.N*state
    conditions = domain_conditions(word)
    @test !isempty(conditions)
    @test domain_conditions(simplify(word)) == conditions
    @test domain(simplify(word)) == domain(word)
    @test codomain(simplify(word)) == codomain(word)

    Symbolics.@variables denominator
    weight = guarded_divide(1, denominator)
    guarded = weight*(a.N + b.N)*state
    requirements = domain_conditions(guarded)
    @test !isempty(requirements)
    @test Set(domain_conditions(simplify(guarded))) == Set(requirements)
    relations = Relations(; assumptions=(Assumption(denominator, Nonzero()),))
    @test simplify(guarded, relations) == simplify(0*state)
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

@testset "Operator action requires all operator systems" begin
    @algebra SupportQubit HilbertSpace(:action_support; dimension=2) begin
        @hermitian N
        @basis state(n ∈ 0:1) begin
            @eigen N => n
        end
    end
    q1, q2, c = SupportQubit(:q1), SupportQubit(:q2), SupportQubit(:c)
    ψ1 = q1.state
    k1, k2, kc = ψ1(1), q2.state(1), c.state(1)
    ψ = k1 * k2 * kc
    H = q1.N + 2 * q2.N + 3 * c.N

    function action_error(f)
        failure = try
            f()
            nothing
        catch exception
            exception
        end
        @test failure isa DimensionMismatch
        return sprint(showerror, failure)
    end

    for message in (action_error(() -> H * ψ1(0)), action_error(() -> ψ1(0)' * H))
        @test occursin(r"\bq2\b", message)
        @test occursin(r"\bc\b", message)
    end
    @test_throws DimensionMismatch q1.N * k2
    @test_throws DimensionMismatch k2' * q1.N
    @test_throws DimensionMismatch (q1.N + q2.N) * (k1 * kc)
    @test_throws DimensionMismatch H * (k1 * k2)
    @test_throws DimensionMismatch (H * k1) * k2 * kc
    @test simplify(q1.N * k1) == k1
    @test quantum_role(k1' * q1.N) === :bra
    @test simplify(k1' * q1.N) == k1'
    @test simplify(k1' * q1.N * k1) == 1
    @test simplify(H * ψ) == 6 * ψ
    @test simplify(H * k1 * k2 * kc) == 6 * ψ
    @test simplify(H * kc * k2 * k1) == 6 * ψ
    @test simplify(k1 * q2.N * k2) == k1 * k2
    @test simplify((q1.N + q2.N) * k1 * q2.N * k2) == 2 * (k1 * k2)
    interleaved_message = action_error(() -> H * k1 * q2.N * k2)
    @test occursin(r"\bc\b", interleaved_message)
    interleaved_bra = k1' * q1.N * k2'
    @test simplify(interleaved_bra * (k1 * k2)) == 1
    @test_throws DimensionMismatch k1' * H * ψ
    @test_throws DimensionMismatch ψ' * H * k1
    @test simplify(2 * H * k1 * (3 // 2) * k2 * kc) == 18 * ψ
    applied_bra = k1' * k2' * kc' * H
    @test domain(applied_bra) == domain(ψ') && codomain(applied_bra) == codomain(ψ')
    @test simplify(applied_bra * ψ) == 6
    scaled_bra = 3 * k1' * k2' * (2 // 3) * kc' * H
    @test simplify(scaled_bra * ψ) == 12
    @test simplify(ψ' * H * ψ) == expectation(ψ, H) == 6
    @test quantum_role(q1.N * q2.N * c.N) === :operator
    @test quantum_role(ψ * ψ') === :operator
    @test quantum_role(k1 * k2') === :map
    dyad = k1 * k1'
    @test quantum_role(dyad * q2.N) === :operator
    @test_throws DimensionMismatch dyad * k2
    @test_throws DimensionMismatch k1 * k1' * k2
    @test_throws DimensionMismatch k2' * dyad
    @test simplify(ψ' * ψ) == 1
    @test simplify(simplify(k1' * k1) * ψ) == ψ
    closed_ket = (k2' * k2) * k1
    @test q2.space in SymbolicQuantumTheory.quantum_systems(closed_ket)
    @test codomain(closed_ket) == Set((q1.space,))
    @test_throws DimensionMismatch q2.N * closed_ket
    @test simplify(q1.N * closed_ket) == k1
end
