using Symbolics: @variables

@testset "Zero exact terms and consecutive ordered powers" begin
    @algebra ZeroSelection begin
        @operator A B C
    end
    A, B, C = ZeroSelection.A, ZeroSelection.B, ZeroSelection.C
    expr = (B + C) * (A * A + A * A * A + B)
    @test set_zero(expr, A * A, A * A * A) == (B + C) * B
    @test set_zero(expr, A; order=2) == (B + C) * B
    @test set_zero(expr, C * C) === expr
    @test set_zero(A * A', A * A) == A * A'
    @test set_zero(A * B * A, A; order=2) == A * B * A
    @test set_zero(A + A * A + A * A * A + B, A; order=3) == A + A * A + B
    @test set_zero((A + B) * (A + B) + C, A + B; order=2) == C
    @test set_zero(A' * A * B + C, A' * A) == C
    @test set_zero(A + cos(B) + cos(C) + sin(A), cos(@...)) == A + sin(A)

    @variables g h
    @test set_zero(g * A + h * B, g) == h * B
    @test set_zero(g^2 * A + g * B, g; order=2) == g * B
    @test set_zero((g^3 + g) * A + h * B, g; order=3) == g * A + h * B
    @test set_zero((1/g + g) * A + B, g; order=1) == (1/g) * A + B
    @test set_zero(g * A * g + B, g; order=2) == B
    @test set_zero(g * A * g * A + B, A; order=2) == B
    @test set_zero(g * A * B * g * A, A; order=2) == g * A * B * g * A
    @test set_zero(2cos(A) + B, A) == 2operator(identitymap(ZeroSelection.space)) + B

    x, y = ZeroSelection(:zero_x), ZeroSelection(:zero_y)
    joint = x.A + y.B
    selected = set_zero(joint, x.A)
    @test domain(selected) == codomain(selected) == domain(joint)
    @test domain(set_zero(joint, x.A, y.B)) == domain(joint)
    @test codomain(set_zero(x.A * y.B, x.A)) == codomain(joint)
    @test simplify(set_zero(A + B, A, B)) == simplify(0 * A)
    @test_throws ArgumentError set_zero(A)
    @test_throws ArgumentError set_zero(A, :unknown)
    for order in (0, -1, 2.0, true)
        @test_throws ArgumentError set_zero(A, A; order)
    end
end

@testset "Zero only complete proportional summands" begin
    @algebra ExactZeroMode begin
        @operator a b
    end
    a, b = ExactZeroMode.a, ExactZeroMode.b
    @variables g h EJ EC

    expression = a + g*a - a - 3*a + a' + g*a*b + b*a + a*a
    @test set_zero(expression, a; exact=true) == a' + g*a*b + b*a + a*a
    @test simplify(set_zero(expression, a)) == simplify(0*a)
    @test set_zero(a' + a + h*a'*b, a'; exact=true) == a + h*a'*b
    @test set_zero(g*a*b + a*b + b*a + a*b*a, a*b; exact=true) == b*a + a*b*a
    @test set_zero(g*a*h*b + b*a, a*b; exact=true) == b*a
    @test set_zero(a + a*a + a*a*a + b, a; exact=true, order=2) == a + a*a*a + b
    @test set_zero(a + a*a + a*a*a + b, a; order=2) == a + b

    nested = b * (a + b)
    @test set_zero(nested, a; exact=true) === nested
    @test set_zero(a + nested, a; exact=true) == nested
    @test set_zero(a + cos(a) + h*cos(b) + cos(a)*b, cos(@...); exact=true) ==
          a + cos(a)*b
    scalar = SymbolicQuantumTheory.CanonicalExpr(g)
    @test set_zero(scalar + h, g; exact=true) == SymbolicQuantumTheory.CanonicalExpr(h)
    weighted = g*a
    @test set_zero(weighted, g; exact=true) === weighted
    @test set_zero(scalar + g^2 + g^3, g; exact=true, order=2) == scalar + g^3

    x, y = ExactZeroMode(:exact_zero_x), ExactZeroMode(:exact_zero_y)
    n1, n2 = x.a'*x.a, y.a'*y.a
    identity = operator(identitymap(x.space)) * operator(identitymap(y.space))
    offset = (-EC - EJ*sqrt(2EC/EJ))*identity
    local_terms = 4EC*n1 + 4EC*n2 - EC*n1*n1
    coupling_body = (x.a + x.a')*(y.a + y.a')
    coupling = h*coupling_body
    h4 = offset + local_terms + coupling
    @test set_zero(h4, identity; exact=true) == local_terms + coupling
    @test set_zero(local_terms + coupling, n1; exact=true) ==
          4EC*n2 - EC*n1*n1 + coupling
    @test set_zero(local_terms + coupling, n1) == 4EC*n2 + coupling

    joint = g*x.a + h*y.b
    removed = set_zero(joint, x.a, y.b; exact=true)
    @test domain(removed) == domain(joint)
    @test codomain(removed) == codomain(joint)
    @test removed == operator(zero(Operators(x.space))) * operator(zero(Operators(y.space)))

    @test keep_only(expression, a) == a + g*a - a - 3*a
    @test keep_only(expression, a', a) == a + g*a - a - 3*a + a'
    @test keep_only(g*a*b + b*a + a*b*a + h*a*b, a*b) == g*a*b + h*a*b
    @test keep_only(a + a*a + a*a*a + b, a; order=2) == a*a
    @test keep_only(scalar + g^2 + g^3, g; order=2) == SymbolicQuantumTheory.CanonicalExpr(g^2)
    @test keep_only(a + cos(a) + h*cos(b) + cos(a)*b, cos(@...)) == cos(a) + h*cos(b)
    @test keep_only(h4, identity, coupling_body) == offset + coupling
    @test keep_only(h4, identity, coupling) == offset + coupling
    @test set_zero(h4, 2*coupling_body; exact=true) == offset + local_terms
    @test keep_only(joint, y.b, x.a) === joint
    selected_local = keep_only(joint, x.a)
    @test selected_local == g*x.a
    @test domain(selected_local) == domain(x.a)
    @test domain(set_zero(joint, y.b; exact=true)) == domain(joint)
    empty_selection = keep_only(joint, a*b)
    @test domain(empty_selection) == domain(joint)
    @test codomain(empty_selection) == codomain(joint)
    @test empty_selection == removed
    @test_throws ArgumentError keep_only(a)
end

@testset "Cutoffs across commuting coefficients" begin
    @algebra CutoffMode begin
        @operator a
        @basis fock(n ∈ ℕ₀) begin
            @action a => sqrt(n) * fock(n-1)
            @action a' => sqrt(n+1) * fock(n+1)
        end
    end
    @variables λ
    a = CutoffMode.a
    quartic = expand(power_series(cos(λ * (a + a')); order=4))
    @test length(terms(quartic)) == 21
    @test length(terms(set_zero(quartic, a, a'; order=2))) == 5
    @test length(terms(set_zero(quartic, λ; order=3))) == 5
end
