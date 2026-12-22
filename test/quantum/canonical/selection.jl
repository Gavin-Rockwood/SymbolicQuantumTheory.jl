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
