using Symbolics: @variables, Symbolics

@testset "Ordered quantum expression selection" begin
    @algebra SelectionAlphabet begin
        @operator A B C
    end
    A, B, C = SelectionAlphabet.A, SelectionAlphabet.B, SelectionAlphabet.C
    @variables θ

    left = cos(A * B)
    right = cos(B * A)
    long = cos(A * B * C)
    H = 3 * left - 2 * right + left + exp(A) + long

    @test find(H, cos) == [left, right, long]
    @test find(H, cos(@...)) == [left, right, long]
    @test find(H, cos(A * @...)) == [left]
    @test find(H, cos(A * B * @...)) == [long]
    @test find(H, cos((@...) * A)) == [right]
    @test find(H, cos(C * @...)) == []
    @test find(H, left) == [left]
    @test first(find(H, @...)) === H
    @test find(cos(left), cos) == [cos(left), left]
    @test find(sin(A - B), sin(A - @...)) == [sin(A - B)]

    @test SymbolicQuantumTheory.terms === Symbolics.terms
    @test terms(H) == [3 * left, -(2 * right), left, exp(A), long]
    @test terms(H; proportional_to=cos(@...)) == [3 * left, -(2 * right), left, long]
    @test terms(H; proportional_to=right) == [-(2 * right)]
    @test terms(H; proportional_to=cos(A * @...)) == [3 * left, left]
    @test terms(H; proportional_to=sin(@...)) == []
    @test coefficient.(terms(H; proportional_to=cos(@...))) == [3, -2, 1, 1]
    @test coefficient(-(2 * A * 3)) == -6
    @test isequal(coefficient(θ * (A + B)), θ)
    @test terms(θ * (A + B)) == [θ * (A + B)]
    @test terms(0 * A; proportional_to=A) == []
    @test_throws ArgumentError coefficient(H)
end

@testset "Selections inherit active algebra bindings" begin
    @algebra SelectionBoson begin
        @operator a
        @derived N = a' * a
        @derived V = cos(a)
    end
    q1, q2 = SelectionBoson(:select_q1), SelectionBoson(:select_q2)
    H = 2 * q1.N + q1.a
    @test terms(H; proportional_to=q1.N) == [2 * q1.N]
    @test terms(H; proportional_to=(@...) * q1.a) == [2 * q1.N]
    @test only(find(cos(q1.N), q1.a)).algebra === q1.N.algebra
    @test only(find(q1.V, q1.a)).algebra === q1.N.algebra
    @test isempty(find(q1.V, q2.a))
    @algebra AlternateSelection q1.space begin
        @operator a
    end
    @test AlternateSelection.a == q1.a
    @test isempty(find(q1.V, AlternateSelection.a))
    @test isempty(terms(H; proportional_to=AlternateSelection.a))
    @test find(cos(q1.a - q1.a'), cos(q1.a - @...)) == [cos(q1.a - q1.a')]
    @test only(find(q1.V + q2.V, q1.a)).algebra === q1.N.algebra
end

@testset "Term selection and exact removal on mixed supports" begin
    @algebra MixedSelectionMode begin
        @operator a
        @derived N = a'*a
    end
    b1, b2 = MixedSelectionMode(:select_b1), MixedSelectionMode(:select_b2)
    square = b1.a^2
    H = 2*b1.a + 3*square + b2.N
    @test terms(H; proportional_to=square) == [3*square]
    @test only(coefficient.(terms(H; proportional_to=square))) == 3
    @test terms(H; proportional_to=b1.a*(@...)) == [3*square]
    @test keep_only(H, square) == 3*square
    @test domain(keep_only(H, square)) == Set((b1.space,))
    @test set_zero(H, b1.a; exact=true) == 3*square + b2.N
    @test domain(set_zero(H, b2.N; exact=true)) == domain(H)
    @test codomain(set_zero(H, b2.N; exact=true)) == codomain(H)

    forward, reverse = b1.a*b2.a, b2.a*b1.a
    @test forward == reverse
    mixed = 2*forward + 3*reverse
    @test only(coefficient.(terms(mixed; proportional_to=forward))) == 2
    @test coefficient(keep_only(mixed, reverse)) == 3
    @test coefficient(set_zero(mixed, reverse; exact=true)) == 2
end

@testset "Named wildcard captures and constraints" begin
    @algebra CapturedAlphabet begin
        @operator A B C
    end
    A, B, C = CapturedAlphabet.A, CapturedAlphabet.B, CapturedAlphabet.C
    x, y, weight = wildcard(:x), wildcard(:y), wildcard(:weight)
    same = cos(x * x)
    expr = 2cos(A*A) - 3cos(A*B) + cos(B*B) + C
    @test find(expr, same) == [cos(A*A), cos(B*B)]
    @test terms(expr; proportional_to=same) == [2cos(A*A), cos(B*B)]
    distinct = match_pattern(cos(x*y); constraints=(p -> p.x != p.y,))
    @test keep_only(expr, distinct) == -(3cos(A*B))
    @test set_zero(expr, distinct; exact=true) == 2cos(A*A) + cos(B*B) + C
    @test isempty(find(expr, match_pattern(cos(x*y); constraints=(p -> false,))))
    @test find(cos(2A) + cos(3B), match_pattern(cos(weight*x); constraints=(p -> p.weight === 2, p -> p.x == A))) ==
          [cos(2A)]
    @test find(cos(A*B), match_pattern(cos(x*(@...)); constraints=(p -> keys(p) == (:x,),))) ==
          [cos(A*B)]
    @test_throws ArgumentError find(expr, match_pattern(cos(x*y); constraints=(p -> p.x,)))
end

@testset "Constrained exponents within expressions" begin
    @algebra PowerSelectionAlphabet begin
        @operator A B C
    end
    q = PowerSelectionAlphabet
    A, B, C = q.A, q.B, q.C
    @variables θ
    n, m, x = wildcard(:n), wildcard(:m), wildcard(:x)
    unequal = match_pattern(A^n * B^m; constraints=(p -> p.n isa Integer && p.m isa Integer && p.n != p.m,))
    balanced = A^n * B^n
    symbolic = A^θ
    mixed = 3A^2*B - 2B^2 + A*B + B*A + A*B*A + C + q.I + symbolic
    selected = [3A^2*B, -(2B^2)]
    @test terms(mixed; proportional_to=unequal) == selected
    @test terms(mixed; proportional_to=balanced) == [A*B, q.I]
    @test keep_only(mixed, unequal) == sum(selected)
    @test set_zero(mixed, unequal; exact=true) == A*B + B*A + A*B*A + C + q.I + symbolic
    @test isempty(terms(2q.I; proportional_to=unequal))
    @test isempty(terms(A^θ; proportional_to=balanced))
    @test isempty(terms(qidentity(PowerSelectionAlphabet(:other).A); proportional_to=balanced))

    held = match_pattern(A^n; constraints=(p -> isequal(p.n, θ),))
    @test terms(A^2 + A^θ; proportional_to=held) == [A^θ]
    @test terms(A^θ; proportional_to=match_pattern(x^n; constraints=(p -> p.x == A && isequal(p.n, θ),))) ==
          [A^θ]
    bounded = match_pattern(A^n * B^m; constraints=(p -> p.n <= 2, p -> p.m == 0))
    @test terms(A^3 + A^2 + B + q.I; proportional_to=bounded) == [A^2, q.I]
    @test terms(cos(A^2*B) + cos(B*A^2); proportional_to=cos(unequal)) == [cos(A^2*B)]

    external = match_pattern(A^n * cos(x); constraints=(p -> p.n == 2 && p.x == B,))
    @test terms(A^2*cos(B) + cos(B)*A^2; proportional_to=external) == [A^2*cos(B)]
    @test terms(A^2*B; proportional_to=match_pattern(A^n*x; constraints=(p -> p.n == 2 && p.x == B,))) ==
          [A^2*B]
    @test terms(A^2; proportional_to=match_pattern(A^n*x; constraints=(p -> p.n == 1 && p.x == A,))) ==
          [A^2]
    @test terms((A*B)^2*C; proportional_to=match_pattern((A*B)^n*x; constraints=(p -> p.n == 2 && p.x == C,))) ==
          [(A*B)^2*C]
    split_run = match_pattern(A^n*x*A^m; constraints=(p -> p.n == 0 && p.m == 1 && p.x == A,))
    @test terms(A^2; proportional_to=split_run) == [A^2]
    @test terms(A^2; proportional_to=match_pattern(A^n*A^m; constraints=(p -> p.n == p.m,))) == [A^2]
    @test terms(cos(A^2); proportional_to=match_pattern(cos(A^n*x*A^m); constraints=(p -> p.n == 0 && p.m == 1,))) ==
          [cos(A^2)]

    @algebra OtherPowerSelection q.space begin
        @operator A
    end
    @test isempty(terms(A^2; proportional_to=OtherPowerSelection.A^n))

    r = PowerSelectionAlphabet(:spectator)
    across = A^n * r.A^n
    @test terms(A*r.A + r.A*A; proportional_to=across) == [A*r.A]
    @test domain(set_zero(A + r.A^2, r.A^n; exact=true)) == Set((q.space, r.space))
end
