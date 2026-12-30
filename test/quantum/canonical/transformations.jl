using Symbolics: @variables

@testset "Collect reciprocal-root weights on a local operator" begin
    @algebra RadicalWeights begin
        @operator N
        @basis state(n ∈ 0:1) begin
            @eigen N => n
        end
    end
    @variables EC EJ
    N = RadicalWeights.N
    r = 2EC/EJ
    H = (2EC/r^(1 // 2))*N + (EJ*sqrt(r))*N - ((1 // 2)*EJ*r)*N
    guarded = (4EC/sqrt(r) - EC)*N
    @test collect_coefficients(H) == guarded
    state = RadicalWeights.state(1)
    @test isequal(simplify(state'*H*state), 4EC/sqrt(r) - EC)
    individual = (2EC/r^(1 // 2) + EJ*sqrt(r) - (1 // 2)*EJ*r)*N
    @test simplify(individual) == guarded
    positive = Relations(; assumptions=(Assumption(EC, Nonnegative()), Assumption(EC, Nonzero()),
                                       Assumption(EJ, Nonnegative()), Assumption(EJ, Nonzero())))
    expected = (sqrt(8EC*EJ) - EC)*N
    @test collect_coefficients(H, positive) == expected
    @test isequal(simplify(state'*H*state, positive), sqrt(8EC*EJ) - EC)
    @test simplify(individual, positive) == expected
end

@testset "Explicit ordered quantum transformations" begin
    @algebra OrderedActions begin
        @operator A B C D
        @products begin
            A * A => 1
        end
    end
    (; A, B, C, D) = OrderedActions
    H = OrderedActions.space
    @variables s t

    square = (A + B) * (A + B)
    expanded = A * A + A * B + B * A + B * B
    @test A * B != B * A
    @test simplify(square) == square
    @test expand(square) == expanded
    @test expand(square).algebra === OrderedActions
    @test expand((A - B) * (C - D)) == A * C - A * D - B * C + B * D
    @test expand(square; max_terms=4) == expanded
    @test_throws ArgumentError expand(square; max_terms=3)
    six_factors = expand(foldl(*, ntuple(_ -> A + B, 6)))
    @test length(six_factors.arguments) == 64
    @test first(six_factors.arguments) == foldl(*, ntuple(_ -> A, 6))
    @test last(six_factors.arguments) == foldl(*, ntuple(_ -> B, 6))
    @test_throws ArgumentError expand(foldl(*, ntuple(_ -> A + B, 40)))
    @test expand(A * A) == A * A
    @test simplify(A * A) == operator(identitymap(H))

    @test collect_coefficients(2 * A * B + B * A - A * B) == A * B + B * A
    @test collect_coefficients(s * A * B + B * A + t * A * B) == (s + t) * A * B + B * A
    @test collect_coefficients(square) == square
    ψ = ket(:ordered_state, H)
    zero_ket = collect_coefficients(A * ψ - A * ψ)
    zero_operator = collect_coefficients(A - A)
    @test quantum_role(zero_ket) === :ket
    @test quantum_role(zero_operator) === :operator
    @test codomain(zero_ket) == domain(zero_operator) == codomain(zero_operator) == Set((H,))
    @test ket_vector(zero_ket) == zero(H)
    @test ket_vector(simplify(zero_operator * ψ)) == zero(H)

    prefix = A * B * C + A * B * D
    suffix = A * C * D + B * C * D
    @test factor_left(prefix) == A * B * (C + D)
    @test factor_right(suffix) == (A + B) * C * D
    @test factor_right(prefix) == prefix
    @test factor_left(suffix) == suffix
    @test factor_left(A * B + 2 * A * C) == A * (B + 2 * C)
    @test factor_right(A * C + 2 * B * C) == (A + 2 * B) * C
    @test anticommutator(A, B) == A * B + B * A

    other = OrderedActions(:ordered_spectator)
    word = A * other.C
    @test factor_right(word + B * other.C) == (A + B) * other.C
    @test factor_left(A + word) == A * (operator(identitymap(other.space)) + other.C)
    joint_zero = collect_coefficients(word - word)
    @test quantum_role(joint_zero) === :operator
    @test domain(joint_zero) == codomain(joint_zero) == Set((H, other.space))

    @testset "Large flat ordered sums" begin
        sqt = SymbolicQuantumTheory
        local_terms = [i * A for i in 1:48]
        remote_terms = [i * other.C for i in 1:40]
        local_sum = sqt.quantum_rebuild(+, local_terms)
        remote_sum = sqt.quantum_rebuild(+, remote_terms)
        grouped = sqt.ordered_sum((local_sum, remote_sum), nothing)
        reordered = sqt.ordered_sum((remote_sum, local_sum), nothing)
        @test terms(grouped) == vcat(local_terms, remote_terms)
        @test grouped == reordered
        @test hash(grouped) == hash(reordered)
        @test grouped != sqt.quantum_rebuild(+, vcat(reverse(local_terms), remote_terms))
    end

    @testset "Shared weights preserve ordered products" begin
        g = s / (s + t)
        half = 1 // 2
        interleaved = g * A * B + half * C - g * B * A + half * D + t * B
        grouped = collect_like_coefficients(interleaved)
        @test grouped == g * (A * B - B * A) + half * (C + D) + t * B
        @test collect_like_coefficients(grouped) == grouped
        @test collect_like_coefficients(g * B^3 * C + g * B * C^3) == g * (B^3 * C + B * C^3)
        @test collect_like_coefficients(s * B^t - s * C^t) == s * (B^t - C^t)
        @test collect_like_coefficients((-g) * A + g * B) == (-g) * (A - B)
        @test collect_like_coefficients(2im * A - 2im * B) == 2im * (A - B)
        @test collect_like_coefficients(2 * A + 2 * B + 2 * A) == 2 * (A + B + A)
        @test expand(collect_like_coefficients(2 * A + 2 * A)) == 2 * A + 2 * A
        @test collect_like_coefficients(s * A + t * A) == s * A + t * A
        @test collect_like_coefficients(A - B + C) == A - B + C
        @test collect_like_coefficients(QExpr(3) + QExpr(3)) == QExpr(3) + QExpr(3)
        @test collect_like_coefficients(joint_zero) == joint_zero
        with_zero = 2 * A + joint_zero + 2 * B
        kept = collect_like_coefficients(with_zero)
        @test kept == 2 * (A + B) + joint_zero
        @test domain(kept) == codomain(kept) == Set((H, other.space))

        product = g * (A - B) * (C + D)
        expected = g * (A * C + A * D - B * C - B * D)
        facts = Relations(positive=(s, t))
        @test expand(product) == expand(product; group_coefficients=false)
        @test length(terms(expand(product))) == 4
        @test expand(product, facts; group_coefficients=true, max_terms=4) == expected
        @test collect_like_coefficients(expand(product), facts) == expected
        @test expand(expected) == expand(product)
        @test_throws ArgumentError expand(product; group_coefficients=true, max_terms=3)
    end

    @testset "Opposite weights with signed rational numerators" begin
        @variables u v
        # The negative sign is distributed into the numerator, including its quotient.
        positive = (2s*t / u + 2s*t) / v
        negative = ((-2s*t) / u - (2 // 1)*s*t) / v
        distinct = (2s*t / u - 2s*t) / v
        interleaved = positive * A * B + distinct * C + negative * B * A
        @test collect_like_coefficients(interleaved) == positive * (A * B - B * A) + distinct * C
        @test collect_like_coefficients(distinct * C + negative * B * A + positive * A * B) ==
              distinct * C + negative * (B * A - A * B)
        @test expand(interleaved * D; group_coefficients=true) ==
              positive * (A * B * D - B * A * D) + distinct * C * D
    end
end

@testset "Bound quantum substitutions and directed rewrites" begin
    H = HilbertSpace(:ordered_rewrites; dimension=2)
    @algebra RewriteActions H begin
        @operator A B C D
        @unitary U V
        @basis state(n ∈ 0:1) begin end
    end
    (; A, B, C, D, U, V) = RewriteActions
    ψ = RewriteActions.state(0)
    pattern = A * B
    expression = A * B * D * A * B * ψ
    first_occurrence = C * D * A * B * ψ
    empty = Relations()
    @test first(substitute(expression, pattern, C)) == expression

    equality = extend(empty, Equation(pattern, C))
    rewritten, scope = substitute(expression, pattern, C, equality)
    @test rewritten == first_occurrence
    @test rewritten.algebra === RewriteActions
    @test first(substitute(rewritten, pattern, C, scope)) == C * D * C * ψ
    @test first(substitute(rewritten, C, pattern, scope)) == expression
    @test first(substitute(B * A * ψ, pattern, C, equality)) == B * A * ψ

    premise = Assumption(A, Property(:enabled_rewrite))
    rule = RewriteRule(pattern, C; premises=(premise,))
    @test first(rewrite_once(expression, rule, empty)) == expression
    @test first(rewrite_once(expression, rule, extend(empty, premise))) == first_occurrence
    @test first(rewrite_once(expression, rule, empty)) == expression
    foreign = with_family(RewriteActions, StateFamily(:foreign_family, H, 0:1))
    @test first(rewrite_once(expression, RewriteRule(foreign.A * foreign.B, foreign.C))) == expression
    foreign_scope = extend(empty, Equation(foreign.A * foreign.B, foreign.C))
    @test first(substitute(expression, pattern, C, foreign_scope)) == expression

    unitary_word = U * V
    unitary_application = C' * U * V * ψ
    unitary_scope = extend(empty, Equation(unitary_word, C))
    @test satisfies(unitary_word, Unitary())
    @test !satisfies(C, Unitary(), unitary_scope)
    replacement, transferred = substitute(unitary_application, unitary_word, C, unitary_scope)
    @test replacement == C' * C * ψ
    @test satisfies(C, Unitary(), transferred)
    @test !satisfies(C, Unitary(), unitary_scope)
    @test simplify(replacement, transferred) == ψ
    @test simplify(replacement, unitary_scope) != ψ
    @test first(rewrite_once(unitary_application, RewriteRule(unitary_word, C))) == unitary_application
end

@testset "Quantum transformations respect pending domains" begin
    H = HilbertSpace(:ordered_restriction)
    D = dense_domain(H, VectorSpace(:ordered_core, ComplexField()))
    R = operator(Map(:R, Hom(D, H)))
    A = operator(:A, H)
    ψ, ϕ = ket(:ψ, H), ket(:ϕ, H)

    guarded_sum = R * (ψ + ϕ)
    distributed = R * ψ + R * ϕ
    sum_conditions = domain_conditions(generate_map(guarded_sum))
    distribution_conditions = domain_conditions(generate_map(distributed))
    @test !isempty(sum_conditions)
    @test expand(guarded_sum) == guarded_sum
    @test factor_left(distributed) == distributed
    distribution_scope = extend(Relations(), sum_conditions..., distribution_conditions...)
    @test expand(guarded_sum, distribution_scope) == distributed
    @test factor_left(distributed, distribution_scope) == guarded_sum

    weighted = 2 * R * ψ + 2 * R * ϕ
    grouped = collect_like_coefficients(weighted)
    @test grouped == 2 * distributed
    @test length(domain_conditions(weighted)) == 2
    @test Set(domain_conditions(grouped)) == Set(domain_conditions(weighted))

    pending, unrestricted = R * ψ, A * ψ
    conditions = domain_conditions(generate_map(pending))
    equality = extend(Relations(), Equation(pending, unrestricted))
    @test !isempty(conditions)
    @test first(substitute(pending, pending, unrestricted, equality)) == pending
    @test first(rewrite_once(pending, RewriteRule(pending, unrestricted))) == pending
    admitted = extend(equality, conditions...)
    @test first(substitute(pending, pending, unrestricted, admitted)) == unrestricted
    @test domain_conditions(generate_map(pending)) == conditions
end

@testset "Flattened and ordered rewrites" begin
    H = HilbertSpace(:rewrite_sum; dimension=2)
    @algebra RewriteSums H begin
        @operator A B C D
    end
    (; A, B, C, D) = RewriteSums
    from = A + B
    scope = extend(Relations(), Equation(from, D))
    rule = RewriteRule(from, D)
    held = adjoint(C + A + B + A + B; auto=false)
    expected_held = adjoint(C + D + A + B; auto=false)
    @test first(substitute(held, from, D, scope)) == expected_held

    propagated = (C + A + B + A + B)'
    adjointed_scope = extend(Relations(), Equation(from', D'))
    @test first(substitute(propagated, from', D', adjointed_scope)) == (C + D + A + B)'
    @test first(rewrite_once(C + A + B, rule)) == C + D
    @test first(substitute(A + C + B, from, D, scope)) == A + C + B
    @test first(rewrite_once(B + A + C, rule)) == B + A + C

    other = RewriteSums(HilbertSpace(:rewrite_sum_spectator; dimension=2))
    written = A * other.A
    permuted = other.A * A
    replacement = B * other.B
    scope = extend(Relations(), Equation(written, replacement))
    @test first(substitute(written, written, replacement, scope)) == replacement
    @test first(substitute(permuted, written, replacement, scope)) === permuted
    @test first(rewrite_once(permuted, RewriteRule(written, replacement))) === permuted
end

@testset "Coefficients by quantum term" begin
    @variables x λ t T
    @algebra CoefficientMode begin
        @operator a
        @basis fock(n ∈ ℕ₀) begin end
    end
    m, other = CoefficientMode(:left), CoefficientMode(:right)
    k0, k1, k2 = m.fock(0), m.fock(1), m.fock(2)
    # The sum of coefficient * term gives back the input.
    function table(expr)
        found = coefficients(expr)
        if !isempty(found)
            rebuilt = sum(value * term for (term, value) in found)
            @test isempty(coefficients(rebuilt - expr))
        end
        return found
    end

    nested = table(k0 + λ * (2 * k1 + im * k2))
    @test nested isa AbstractDict
    @test collect(keys(nested)) == [k0, k1, k2]
    @test nested[k0] == 1
    @test isequal(nested[k1], 2λ) && isequal(nested[k2], im * λ)

    bras = table(3 * k0' + (im * k1)')
    @test collect(bras) == [k0' => 3, k1' => -im]

    words = table(2 * m.a' * m.a - m.a * m.a' + (-2//3) * m.a'^2 + (2 - im) * m.a' * m.a')
    @test collect(keys(words)) == [m.a' * m.a, m.a * m.a', m.a' * m.a']
    @test words[m.a' * m.a] == 2 && words[m.a * m.a'] == -1
    @test words[m.a'^2] == 4//3 - im

    outer = table(x * (k0 * k1'))
    @test length(outer) == 1 && isequal(outer[k0 * k1'], x)

    joint = table(2 * (m.fock(0) * other.fock(1)) - other.fock(0) * m.fock(1))
    @test length(joint) == 2
    @test joint[other.fock(1) * m.fock(0)] == 2
    @test joint[m.fock(1) * other.fock(0)] == -1
    product = table(m.fock(0) * other.fock(1))
    @test collect(product) == [other.fock(1) * m.fock(0) => 1]

    @test collect(table(2 * k1 + k0 + 3 * k1)) == [k1 => 5, k0 => 1]
    @test isempty(coefficients(m.a - m.a))
    @test isempty(coefficients(x * m.a - x * m.a))
    @test collect(coefficients((x + 1) * k0 + k1 - x * k0 - k0)) == [k1 => 1]
    @test isempty(coefficients(0 * k0)) && isempty(coefficients(SymbolicQuantumTheory.CanonicalExpr(0)))

    one_term = m.a^0
    shifted = table(2 + m.a)
    @test collect(shifted) == [one_term => 2, m.a => 1]
    merged = table(m.a + 3 * one_term + 2)
    @test length(merged) == 2 && merged[one_term] == 5 && merged[m.a] == 1
    unit = SymbolicQuantumTheory.CanonicalExpr(1)
    @test collect(coefficients(SymbolicQuantumTheory.CanonicalExpr(3))) == [unit => 3]
    @test isequal(coefficients(SymbolicQuantumTheory.CanonicalExpr(x))[unit], x)

    g = Point(ComplexField(), :g)
    @test collect(coefficients(g * m.a)) == [m.a => g]

    held = integral(t * m.a, t, (0, T))
    wave = cos(m.a + m.a')
    whole = table(2 * held - wave)
    @test collect(whole) == [held => 2, wave => -1]

    @test_throws ArgumentError coefficients((m.a + m.a')^3; max_terms=4)

    series = coefficients((k0, 2 * k1 - k0, 0 * k0))
    @test collect(keys(series)) == [k0, k1]
    @test series[k0] == (1, -1, 0) && series[k1] == (0, 2, 0)
    @test series[k0][3] === 0 && series[k1][1] === 0

    # Scalar addends inside a product distribute too.
    a, b = m.a, other.a
    scaled = table(x * (a + 1))
    @test collect(keys(scaled)) == [a, one_term] && all(value -> isequal(value, x), values(scaled))
    @test collect(table((a + 1) * k0)) == [a * k0 => 1, k0 => 1]
    @test collect(table(k0' * (a + 1))) == [k0' * a => 1, k0' => 1]
    @test collect(table((a + x) * a')) |> pairs ->
          first.(pairs) == [a * a', a'] && isequal(last.(pairs), [1, x])
    @test collect(table((a + 1) * (a + 1))) == [a^2 => 1, a => 2, one_term => 1]
    joint_one = a^0 * b^0
    both = table((a + 1) * (b + 2))
    @test collect(both) == [a * b => 1, a => 2, b => 1, joint_one => 2]
    @test both[b^0 * a^0] == 2
    @test collect(table(3 + a + b)) == [joint_one => 3, a => 1, b => 1]
    @test collect(coefficients(one_term)) == [one_term => 1]
    @test collect(coefficients(one_term + b^0)) == [joint_one => 2]
    @test collect_coefficients(one_term + b^0) == 2 * joint_one
    constant = a + 2 * one_term + b + 3 * b^0 + 4
    @test collect(table(constant)) == [a => 1, joint_one => 9, b => 1]
    @test collect_coefficients(constant) == a + 9 * joint_one + b
    @test coefficient(constant, joint_one) == coefficient(constant, b^0 * one_term) == 9
    @test coefficient(constant, 2 * joint_one) == 9 // 2
    @test coefficient(constant, a) == coefficient(constant, b) == 1
    @test isempty(coefficients(one_term + b^0 - 2))
    # Cancelled operators still say which space the scalar acts on.
    @test collect(table((a + 1) - (2 + a))) == [one_term => -1]
    @test_throws ArgumentError coefficients((a + 1) * (a + 1); max_terms=3)
end
