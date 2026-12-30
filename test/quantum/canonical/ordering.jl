@testset "Directed ordering uses the declared commutator and anticommutator" begin
    @algebra CommutingCorrections begin
        @operator A B C D
        @commutators begin
            [B, A] => 1
            [A, D] => C
            [C, B] => 0
        end
    end
    (; A, B, C, D) = CommutingCorrections
    identity_operator = operator(identitymap(CommutingCorrections.space))
    result = order_operators(B * A, (A, B); trace=true)
    @test result.expression == A * B + identity_operator
    @test result.expression.algebra === CommutingCorrections
    @test isempty(result.unresolved)
    step = only(result.steps)
    @test step.pair == (B, A)
    @test step.rule == first(CommutingCorrections.commutators)
    @test isempty(step.premises)
    @test step.result == result.expression
    @test order_operators(A * B, (B, A)) == B * A - identity_operator
    @test order_operators(B * B * A, (A, B)) == A * B * B + 2 * B
    @test order_operators(D * A, (A, D)) == A * D - C
    @test order_operators(C * B, (B, C)) == B * C
    @test order_operators(B * C * A, (A, B)) == B * C * A
    @test_throws ArgumentError order_operators(B * A, (A, A, B))
    @test_throws ArgumentError order_operators(B * A, (A, B); max_steps=0)
    @test_throws ArgumentError order_operators(B * A, (A, B); max_terms=1)

    @algebra AnticommutingCorrections begin
        @operator A B C D
        @products begin
            anticommutator(B, A) => 0
            anticommutator(D, C) => 1
        end
    end
    a, b, c, d = AnticommutingCorrections.A, AnticommutingCorrections.B,
                 AnticommutingCorrections.C, AnticommutingCorrections.D
    unit = operator(identitymap(AnticommutingCorrections.space))
    @test order_operators(b * a, (a, b)) == -(a * b)
    @test order_operators(d * c, (c, d)) == -(c * d) + unit
end

@testset "Scoped ordering, unresolved pairs, and cycle detection" begin
    H = HilbertSpace(:ordering_scope)
    A, B = operator(:A, H), operator(:B, H)
    word = B * A
    unknown = order_operators(word, (A, B); trace=true)
    @test unknown.expression == word
    @test isempty(unknown.steps)
    @test only(unknown.unresolved).pair == (B, A)
    @test only(unknown.unresolved).reason === :unknown
    equality = extend(Relations(), Equation(word, A * B))
    @test order_operators(word, (A, B), equality) == word

    premise = Assumption(B, Property(:exchange_enabled))
    law = RewriteRule(commutator(B, A), QExpr(0); premises=(premise,))
    pending = extend(Relations(), law)
    guarded = order_operators(word, (A, B), pending; trace=true)
    @test guarded.expression == word
    @test isempty(guarded.steps)
    @test only(guarded.unresolved).reason === :guard
    granted = extend(pending, premise)
    @test simplify(word, granted) == word
    moved = order_operators(word, (A, B), granted; trace=true)
    @test moved.expression == A * B
    move = only(moved.steps)
    @test move.rule == law
    @test move.premises == (premise,)
    @test move.result == moved.expression
    @test isempty(moved.unresolved)
    @test order_operators(word, (A, B), pending) == word

    cycle = extend(Relations(), RewriteRule(commutator(B, A), B * A))
    @test_throws "cycle" order_operators(word, (A, B), cycle)
end

@testset "Repeated charge exchanges and disjoint systems" begin
    @algebra OrderingCharge begin
        @operator N
        @unitary S
        @commutators begin
            [N, S] => S
        end
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + 1)
        end
    end
    (; N, S, charge) = OrderingCharge
    word = N * N * S
    ordered = S * N * N + 2 * S * N + S
    trace = order_operators(word, (S, N); trace=true)
    @test trace.expression == ordered
    @test isempty(trace.unresolved)
    @test length(trace.steps) == 3
    @test first(trace.steps).result == N * S * N + N * S
    @test order_operators(word, (S, N); max_steps=3) == ordered
    @test_throws ArgumentError order_operators(word, (S, N); max_steps=2)
    @test operator_matrix(word, charge; labels=-1:2) ==
          operator_matrix(ordered, charge; labels=-1:2)
    action = order_operators(word * charge(0), (S, N))
    @test action == expand(ordered * charge(0))
    @test simplify(action) == charge(1)

    q1, q2 = OrderingCharge(:order_left), OrderingCharge(:order_right)
    initial = q1.N * q2.S
    independent = order_operators(initial, (q2.S, q1.N); trace=true)
    @test independent.expression.arguments == (q2.S, q1.N)
    @test only(independent.steps).rule === :independent_systems
    @test only(independent.steps).pair == (q1.N, q2.S)
    @test isempty(independent.unresolved)
    @test domain(independent.expression) == codomain(independent.expression) == Set((q1.space, q2.space))
end

@testset "Ordering preserves unresolved application domains" begin
    H = HilbertSpace(:restricted_ordering)
    D = dense_domain(H, VectorSpace(:ordering_core, ComplexField()))
    R = operator(Map(:R, Hom(D, H)))
    A = operator(:A, H)
    ψ = ket(:ψ, H)
    word = R * A * ψ
    pending = domain_conditions(generate_map(word))
    @test !isempty(pending)
    law = RewriteRule(commutator(R, A), QExpr(0))
    scope = extend(Relations(), law)
    @test order_operators(word, (A, R), scope) == word
    result = order_operators(word, (A, R), scope; trace=true)
    @test isempty(result.steps)
    @test only(result.unresolved).pair == (R, A)
    @test domain_conditions(generate_map(result.expression)) == pending
end

using Symbolics: @variables

@testset "Default normal ordering of formal ladder operators" begin
    @algebra OrderedBoson begin
        @operator a B
        @order a' a
        @commutators begin
            [a, a'] => 1
        end
        @basis fock(n ∈ ℕ₀) begin
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end

    b, other = OrderedBoson(:ordered_b), OrderedBoson(:ordered_other)
    creation, annihilation = b.a', b.a
    I_b = operator(identitymap(b.space))
    @test b.order == (creation, annihilation)
    @test all(op -> op.algebra === b.a.algebra, b.order)
    @test other.order == (other.a', other.a)
    @test !isbounded(generate_map(annihilation))
    @test_throws ArgumentError generate_map(creation)

    unordered = annihilation * creation
    normal = creation * annihilation + I_b
    @test order_operators(unordered) == normal
    @test simplify(unordered) == normal

    scaled_word = 2 * creation * 3 * annihilation
    @test SymbolicQuantumTheory.flat_operator_action_word(scaled_word)
    @test !SymbolicQuantumTheory.flat_operator_action_word(creation * b.fock(1))
    @test !SymbolicQuantumTheory.flat_operator_action_word(b.fock(1)' * creation)
    @test !SymbolicQuantumTheory.flat_operator_action_word(creation * (creation + annihilation))

    adjoint_context = SymbolicQuantumTheory.SimplificationContext(scaled_word.algebra, Relations(), Ref(1000))
    adjoint_proofs = adjoint_context.symbolic_adjoint_proofs
    check_adjoint(term) = SymbolicQuantumTheory.cached_adjoints_in_action(term, adjoint_proofs)
    @test check_adjoint(2 * creation * annihilation)
    @test check_adjoint(3 * creation^3)
    @test length(adjoint_proofs) == 1
    @test check_adjoint(other.a')
    @test length(adjoint_proofs) == 2
    @test check_adjoint(b.fock(1)') == SymbolicQuantumTheory.contains_symbolic_operator_adjoint(b.fock(1)')
    @variables proof_fact
    different_facts = SymbolicQuantumTheory.nested_simplification_context(
        adjoint_context; relations=Relations(positive=(proof_fact,)))
    @test isempty(different_facts.symbolic_adjoint_proofs)
    @test simplify(scaled_word) == 6 * creation * annihilation
    @test simplify(creation * b.fock(1)) == SymbolicQuantumTheory.exact_scalar_call(sqrt, 2) * b.fock(2)
    @test simplify(b.fock(1)' * creation * b.fock(0)) == 1

    signed = -(2 * (3 * creation) * annihilation)
    repeated_signed = -(4 * (5 * creation) * creation)
    slots_input = signed + repeated_signed + other.a'
    slots_counts = SymbolicQuantumTheory.SimplificationCounters()
    slots_result = SymbolicQuantumTheory.simplify_quantum_scheduled(
        slots_input, slots_input.algebra, Relations(), 1000; counters=slots_counts)
    @test coefficients(slots_result) == coefficients(simplify(signed) + simplify(repeated_signed) + other.a')
    @test slots_counts.ordered_sum_slot_edits == 2
    @test slots_counts.ordered_sum_slot_reuses >= 2
    native_annihilation = generate_map(annihilation)
    composed_annihilation = QExpr(identitymap(domain(native_annihilation)) ∘ native_annihilation)
    @test isequal(composed_annihilation, annihilation)
    slot_ranks = SymbolicQuantumTheory.ordered_sum_slot_ranks(b, Relations())
    @test !SymbolicQuantumTheory.slot_ordered_word((creation, composed_annihilation), 1, slot_ranks)
    @test_throws "rewrite step limit" simplify(slots_input; max_steps=0)

    @variables z_slot
    guarded_slot = guarded_divide(1, z_slot) * creation * annihilation
    mixed_slots = signed + guarded_slot
    slot_context = SymbolicQuantumTheory.SimplificationContext(
        mixed_slots.algebra, Relations(), Ref(1000))
    prepared_slots = SymbolicQuantumTheory.prepare_ordered_sum_slots(mixed_slots, slot_context)
    @test prepared_slots === nothing || prepared_slots.slots[2] === nothing
    @test_throws "operator adjoint requires boundedness" simplify(mixed_slots)
    unit_slot = 2 * ((1//2) * creation) * annihilation
    @test coefficients(simplify(signed + unit_slot)) ==
          coefficients(simplify(signed) + simplify(unit_slot))

    powers = (creation + annihilation)^4 + (creation + annihilation)^6
    wrapped_powers = b.B * powers
    handoff_counts = SymbolicQuantumTheory.SimplificationCounters()
    handoff_result = SymbolicQuantumTheory.simplify_quantum_scheduled(
        wrapped_powers, wrapped_powers.algebra, Relations(), 1000; counters=handoff_counts)
    traced_powers = order_operators(powers; trace=true).expression
    @test coefficients(handoff_result) == coefficients(b.B * traced_powers)
    @test handoff_counts.ordered_polynomial_slot_handoffs > 0
    @test handoff_counts.ordered_sum_slot_reuses >= handoff_counts.ordered_polynomial_slot_handoffs
    @test_throws "rewrite step limit" simplify(wrapped_powers; max_steps=0)

    # A context alone does not opt an internal caller into slot handoff.
    power_context = SymbolicQuantumTheory.SimplificationContext(powers.algebra, Relations(), Ref(1000))
    raw_powers = SymbolicQuantumTheory.early_polynomial_ordering(
        powers, powers.algebra, Relations(), Ref(1000), 4096, nothing)
    context_only = SymbolicQuantumTheory.early_polynomial_ordering(
        powers, powers.algebra, Relations(), Ref(1000), 4096, nothing; slot_context=power_context)
    @test raw_powers !== nothing && isequal(context_only, raw_powers)

    crossings = annihilation^2 * creation^2 - creation^2 * annihilation^2 +
                annihilation * creation - creation * annihilation
    counts = SymbolicQuantumTheory.SimplificationCounters()
    batch = SymbolicQuantumTheory.simplify_quantum_scheduled(
        crossings, crossings.algebra, Relations(), 1000; counters=counts)
    traced = order_operators(crossings; trace=true).expression
    @test coefficients(batch) == coefficients(traced) == coefficients(4creation * annihilation + 3I_b)
    @test counts.plain_ordering_rounds > 1
    @test counts.plain_ordering_terms > counts.plain_ordering_rounds
    @test_throws "rewrite step limit" simplify(crossings; max_steps=0)

    nested = b.B * crossings
    nested_counts = SymbolicQuantumTheory.SimplificationCounters()
    nested_result = SymbolicQuantumTheory.simplify_quantum_scheduled(
        nested, nested.algebra, Relations(), 1000; counters=nested_counts)
    @test nested_counts.plain_ordering_rounds == 0
    @test nested_counts.sum_endpoint_reuses > 0
    @test coefficients(nested_result) == coefficients(b.B * batch)

    # Rebuilding a sum with an ordered child must keep the spectator's
    # boundary, including when the correction itself is a sum.
    input = unordered + other.a'
    counters = SymbolicQuantumTheory.SimplificationCounters()
    reordered = SymbolicQuantumTheory.simplify_quantum_scheduled(
        input, input.algebra, Relations(), 1000; counters)
    @test coefficients(reordered) == coefficients(normal + other.a')
    @test domain(reordered) == codomain(reordered) == Set((b.space, other.space))
    closed = b.fock(0)' * b.fock(0)
    spectator_sum = simplify(closed + other.a')
    @test domain(spectator_sum) == codomain(spectator_sum) == Set((other.space,))
    record = order_operators(unordered; trace=true)
    @test record.expression == normal
    @test only(record.steps).pair == (annihilation, creation)
    @test isempty(record.unresolved)
    @test domain(record.expression) == codomain(record.expression) == Set((b.space,))
    @test order_operators(unordered, (annihilation, creation)) == unordered
    @test order_operators(creation * annihilation, (annihilation, creation)) == unordered - I_b
    @test_throws ArgumentError order_operators(unordered; max_steps=0)
    @test_throws ArgumentError order_operators(unordered; max_terms=1)
    @test simplify(annihilation * b.B * creation) == annihilation * b.B * creation

    fourth = annihilation * annihilation * creation * creation
    @test simplify(fourth) == creation * creation * annihilation * annihilation +
                              4 * creation * annihilation + 2 * I_b
    @test simplify(annihilation * creation * b.fock(2)) == 3 * b.fock(2)
    factored = (creation - annihilation) * (creation - annihilation)
    reduced = simplify(expand(factored))
    @test coefficients(simplify(factored)) == coefficients(reduced)
    @test coefficient.(terms(reduced)) == [1, -2, -1, 1]
    @test length(terms(reduced; proportional_to=creation * creation)) == 1
    @test length(terms(reduced; proportional_to=creation * annihilation)) == 1
    @test length(terms(reduced; proportional_to=I_b)) == 1
    @test length(terms(reduced; proportional_to=annihilation * annihilation)) == 1

    @variables g
    facts = extend(Relations(), Assumption(g, Nonzero()))
    @test order_operators(g * unordered; relations=facts) ==
          g * creation * annihilation + g * I_b

    spectator = other.a'
    connected = spectator * annihilation * creation
    result = order_operators(connected; trace=true)
    @test first(result.expression.arguments).arguments == (spectator, creation, annihilation)
    @test length(result.steps) == 1
    @test isempty(result.unresolved)
    @test domain(result.expression) == codomain(result.expression) == Set((b.space, other.space))
    @test order_operators(annihilation * other.a' * creation) ==
          annihilation * other.a' * creation
end

@testset "Factored polynomials use declared scalar exchanges" begin
    @algebra PolynomialExchange begin
        @operator P Q Barrier
        @operator X :hermitian :unitary
        @commutators begin
            [Q, P] => 2
        end
        @order P Q
    end
    q, r = PolynomialExchange(:polynomial_q), PolynomialExchange(:polynomial_r)
    (; P, Q, Barrier) = q
    small = (P + Q)^3
    @test coefficients(order_operators(small)) == coefficients(order_operators(small; trace=true).expression)
    @test coefficient(order_operators(small), P) == 6
    @test coefficients(simplify(small)) == coefficients(order_operators(small))
    @test_throws "rewrite step limit" simplify(small; max_steps=0)
    @algebra PolynomialSpectator begin
        @operator X Y
        @products begin
            X * X => Y
        end
    end
    spectator = PolynomialSpectator.X^2
    @test coefficients(simplify(small + spectator)) ==
          coefficients(order_operators(small) + PolynomialSpectator.Y)

    series = power_series(cos(P + Q); order=8)
    @test_throws "max_terms" expand(series; max_terms=60)
    ordered = order_operators(series; max_terms=60)
    @test length(terms(ordered)) == 18
    @test coefficient(ordered, P^8) == 1//40320
    @test coefficient(ordered, q.I) == 3//8
    @test coefficients(order_operators(series, (P, Q); max_terms=60)) == coefficients(ordered)
    @variables α
    weighted = order_operators(power_series(sin(α * (P + Q)); order=7); max_terms=60)
    @test iszero(simplify(coefficient(weighted, P^7) + (1//5040) * α^7; expand=true))
    @test_throws "max_steps" order_operators(series; max_steps=0)
    @test_throws "max_terms" order_operators(series; max_terms=10)

    unrelated = Q * Barrier * P + P * r.Q
    mixed = power_series(exp(r.P+r.Q); order=4) + series + unrelated
    expected = ordered + order_operators(power_series(exp(r.P+r.Q); order=4)) + unrelated
    @test coefficients(order_operators(mixed)) == coefficients(expected)
    @test domain(order_operators(mixed)) == domain(mixed)
    @test coefficients(simplify(mixed)) == coefficients(simplify(expected))
    @test domain(simplify(mixed)) == domain(mixed)
    @test coefficients(order_operators((Q + Barrier)*P)) ==
          coefficients(order_operators((Q + Barrier)*P; trace=true).expression)
end

@testset "Factored simplification preserves competing rules" begin
    @algebra PriorityPolynomial begin
        @operator P Q Replacement
        @commutators begin
            [Q, P] => 1
        end
        @products begin
            P * P => Replacement
        end
        @order P Q
    end
    (; P, Q, Replacement) = PriorityPolynomial
    factored = (P + Q)^2
    @test simplify(factored) == factored
    @test simplify(factored + 2factored) == factored + 2factored
    @test coefficient(simplify(expand(factored)), Replacement) == 1
end

@testset "Factored ordering with symbolic exchange coefficients" begin
    @variables κ x y z
    @algebra SymbolicPolynomialExchange begin
        @operator P Q
        @commutators begin
            [Q, P] => κ
        end
        @order P Q
    end
    q = SymbolicPolynomialExchange
    (; P, Q) = q
    polynomial = (x*P + y*Q)^5
    ordered = order_operators(polynomial; max_terms=24)
    @test_throws "max_terms" expand(polynomial; max_terms=24)
    @test iszero(simplify(coefficient(ordered, P^3) - 10κ*x^4*y; expand=true))
    @test iszero(simplify(coefficient(ordered, P) - 15κ^2*x^3*y^2; expand=true))
    reference = order_operators(polynomial; trace=true).expression
    @test all(values(coefficients((ordered, reference)))) do (left, right)
        iszero(simplify(left - right; expand=true))
    end
    @test domain(ordered) == domain(polynomial)

    guarded = (guarded_divide(1, z) * P + Q)^2
    pending = SymbolicQuantumTheory.joint_domain_conditions(guarded, Relations())
    @test !isempty(pending)
    @test SymbolicQuantumTheory.joint_domain_conditions(order_operators(guarded), Relations()) == pending
end

@testset "Factored ordering reuses successive powers within the work limit" begin
    @algebra PrefixExchange begin
        @operator P Q
        @commutators begin
            [Q, P] => 2
        end
        @order P Q
    end
    (; P, Q) = PrefixExchange
    word = P + Q
    polynomial = word^2 + 3word^4 + 2word^4 + 5word^6
    ordered = order_operators(polynomial; max_steps=26)
    reference = order_operators(polynomial; trace=true).expression
    @test all(values(coefficients((ordered, reference)))) do (left, right)
        iszero(simplify(left - right; expand=true))
    end
    simplified = simplify(polynomial)
    @test all(values(coefficients((simplified, reference)))) do (left, right)
        iszero(simplify(left - right; expand=true))
    end
    @test_throws "max_steps" order_operators(polynomial; max_steps=25)
    @test_throws "max_terms" order_operators(polynomial; max_terms=8)
    large = order_operators(word^32)
    exact_identity = factorial(big(32)) ÷ factorial(big(16))
    @test isequal(coefficient(large, PrefixExchange.I), SymbolicQuantumTheory.basis_literal(exact_identity))
    @test_throws "max_steps" order_operators(polynomial; trace=true, max_steps=46)
end

@testset "Finite ordering sums include affine shifts and several generators" begin
    @variables κ x
    @algebra AffineExchange begin
        @operator P Q R
        @commutators begin
            [Q, P] => κ
            [R, P] => 2
            [R, Q] => 3
        end
        @order P Q R
    end
    a = AffineExchange
    (; P, Q, R) = a
    power = (x*P + 2Q + 3R + 5a.I)^4
    ordered = order_operators(power)
    # Tracing retains explicitly written identity factors. The scalar form
    # supplies the same shift without introducing those extra factors.
    reference = order_operators((x*P + 2Q + 3R + 5)^4; trace=true).expression
    @test all(values(coefficients((ordered, reference)))) do (left, right)
        iszero(simplify(left - right; expand=true))
    end
    central = 2κ*x + 6x + 18
    expected = 625 + 150central + 3central^2
    @test iszero(simplify(coefficient(ordered, a.I) - expected; expand=true))
    @test domain(ordered) == codomain(ordered) == Set((a.space,))
end

@testset "Early ordering combines powers before materializing monomials" begin
    @algebra CombinedPolynomialExchange begin
        @operator P Q Spectator
        @commutators begin
            [Q, P] => 2
        end
        @order P Q
    end
    a, b = map(CombinedPolynomialExchange, (:combined_local, :combined_spectator))
    word = a.P + a.Q
    polynomial = word^4 + b.Spectator - word^4 + 2word^4 + 3word^6
    counts = SymbolicQuantumTheory.SimplificationCounters()
    result = SymbolicQuantumTheory.early_polynomial_ordering(
        polynomial, polynomial.algebra, Relations(), Ref(1000), 4096, counts)
    expected = order_operators(polynomial; trace=true).expression
    @test coefficients(result) == coefficients(expected)
    @test counts.ordered_polynomial_materializations == 16
    @test result.arguments[10] === b.Spectator

    canceled = word^4 - word^4 + b.Spectator
    retained_paths = SymbolicQuantumTheory.early_polynomial_ordering(
        canceled, canceled.algebra, Relations(), Ref(1000), 4096, nothing)
    @test domain(retained_paths) == codomain(retained_paths) == Set((a.space, b.space))
    @test coefficient(retained_paths, b.Spectator) == 1

    @variables z
    guard = Assumption(z, Nonzero())
    guarded = guarded_divide(1, z) * word^4 + word^6
    @test guard in domain_conditions(simplify(guarded))
end

@testset "Independent native coefficient entries preserve order and charges" begin
    sqt = SymbolicQuantumTheory
    degree = 32
    base = sqt.OrderedPolynomial((1, 0) => 1, (0, 1) => 1)
    exchanges = Dict((2, 1) => 2)
    written = [(i, j) for i in degree:-1:0 for j in 0:degree-i if iseven(degree-i-j)]
    entries = length(written)
    context = (; relations=Relations(), exchanges, zero_powers=(0, 0), max_terms=entries,
                remaining=Ref(entries), step_limit_message="coefficient steps exhausted", width=Ref(0))
    counts = sqt.SimplificationCounters()
    table = sqt.affine_polynomial_power(base, degree, context, counts)
    @test collect(keys(table)) == written
    @test context.remaining[] == 0
    @test context.width[] == entries
    @test counts.threaded_affine_entries == (Threads.nthreads() > 1 ? entries : 0)
    @test all(written) do (i, j)
        correction_power = (degree - i - j) ÷ 2
        expected = factorial(big(degree)) ÷ (factorial(big(i)) * factorial(big(j)) * factorial(big(correction_power)))
        isequal(table[(i, j)], sqt.basis_literal(expected))
    end
    @test_throws "max_terms" sqt.affine_polynomial_power(
        base, degree, merge(context, (; max_terms=entries - 1, remaining=Ref(entries))))
    @test_throws "coefficient steps exhausted" sqt.affine_polynomial_power(
        base, degree, merge(context, (; remaining=Ref(entries - 1))))

    @algebra ThreadedSlotBasis begin
        @operator a
        @order a' a
        @commutators begin
            [a, a'] => 1
        end
        @basis state(n ∈ ℕ₀) begin
            @action a' => sqrt(n + 1) * state(n + 1)
        end
    end
    a = ThreadedSlotBasis.a
    factors = 2:145
    input = sum(2 * (j * a') for j in factors)
    slot_counts = sqt.SimplificationCounters()
    slots_context = sqt.SimplificationContext(
        input.algebra, Relations(), Ref(length(factors)); counters=slot_counts)
    staged = sqt.prepare_ordered_sum_slots(input, slots_context)
    @test staged.change.cost == staged.edits == length(factors)
    @test staged.slots == [(2j) * a' for j in factors]
    @test slot_counts.threaded_slot_entries == (Threads.nthreads() > 1 ? length(factors) : 0)
    @test slots_context.remaining[] == length(factors)
    short_context = sqt.SimplificationContext(input.algebra, Relations(), Ref(length(factors) - 1))
    @test sqt.prepare_ordered_sum_slots(input, short_context) === nothing
end
