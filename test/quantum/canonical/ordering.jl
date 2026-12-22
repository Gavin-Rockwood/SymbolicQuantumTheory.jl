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
    @test simplify(factored) == factored
    reduced = simplify(expand(factored))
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
