using Symbolics: @variables
import TermInterface

@testset "Field-specific scalar handling" begin
    R, C = RealField(), ComplexField()
    V = VectorSpace(:V, C)
    real_linear = Map(:conj, V, V; properties=(Linear(R),))
    complex_linear = Map(:T, Hom(C, V, V))
    v, w = Point(V, :v), Point(V, :w)

    @test islinear(real_linear, R)
    @test !islinear(real_linear, C)
    @test real_linear(2 * v) == 2 * real_linear(v)
    r = Point(R, :r)
    @test belongs(r, C)
    @test real_linear(r * v) == r * real_linear(v)
    restricted = Map(:restricted, Hom(R, V, V))
    @test (2 * restricted)(v) == 2 * restricted(v)
    @test real_linear(v + w) == real_linear(v) + real_linear(w)
    @test real_linear(im * v) != im * real_linear(v)
    @test real_linear(im * v).arguments == (real_linear, im * v)
    @test complex_linear(im * v) == im * complex_linear(v)
    @test complex_linear(2 * v + im * w) ==
          2 * complex_linear(v) + im * complex_linear(w)
end

@testset "Pointwise operations and coefficient collection" begin
    R = RealField()
    V, W = (VectorSpace(name, R) for name in (:V, :W))
    S, T = (Map(name, Hom(V, W)) for name in (:S, :T))
    v = Point(V, :v)

    @test (S + T).space == Hom(V, W)
    @test (S + T)(v) == S(v) + T(v)
    @test (3 * S)(v) == 3 * S(v)
    @test addition(Hom(V, W))(S, T) == S + T

    H = End(V)
    A, B = (Map(name, H) for name in (:A, :B))
    AB, BA = A ∘ B, B ∘ A
    @variables a b
    repeated = a * AB + b * AB
    different_order = a * AB + b * BA
    @test collect_coefficients(repeated) == (a + b) * AB
    @test collect_coefficients(different_order) == different_order
    commutes = extend(Relations(), Equation(AB, BA))
    @test collect_coefficients(different_order, commutes) == (a + b) * AB
    @test collect_coefficients(different_order) == different_order
    @test AB != BA
    @test collect_coefficients(repeated).space == H
    @test collect_coefficients(a * AB + b * (A ∘ identitymap(V) ∘ B)) == (a + b) * AB
end

@testset "Algebraic expression guards and rebuilding" begin
    R = RealField()
    V = VectorSpace(:V, R)
    T = Map(:T, End(V))
    v, w, u = (Point(V, name) for name in (:v, :w, :u))
    expr = 2 * v + u
    relations = extend(Relations(), Equation(v, w))
    rewritten, _ = substitute(expr, v, w, relations)
    @test rewritten == 2 * w + u
    @test expr == 2 * v + u
    @test TermInterface.maketerm(Point, +, (2 * w, u), TermInterface.metadata(expr)) == rewritten

    @variables a
    quotient = guarded_divide(a, a)
    requirement = Assumption(a, Nonzero())
    scaled = quotient * v
    @test requirement in domain_conditions(scaled)
    pending = T(scaled)
    @test requirement in domain_conditions(pending)
    @test_throws ArgumentError TermInterface.maketerm(Point, evaluate, (T, v),
                                                      TermInterface.metadata(pending))
    @test pending != T(v)
    scope = extend(Relations(), requirement)
    @test isempty(domain_conditions(scaled, scope))
    @test evaluate(T, scaled, scope) == T(v)
    @test requirement in domain_conditions(scaled)
end

@testset "Zero maps, scalar evaluations and operator substitution" begin
    R = RealField()
    V, W = (VectorSpace(name, R) for name in (:V, :W))
    H = Hom(V, W)
    S, T, U = (Map(name, H) for name in (:S, :T, :U))
    v = Point(V, :v)
    @test zero(H)(v) == zero(W)
    @test belongs(zero(H), H)
    @test S + zero(H) == S
    @test_throws ArgumentError im * v

    coefficient_map = Map(:coefficient, Hom(V, R))
    c = coefficient_map(v)
    @test belongs(c, R)
    @test c * v == scalar_multiplication(V)(c, v)
    @test T(c * v) == c * T(v)

    expr = 2 * S + U
    scope = extend(Relations(), Equation(S, T))
    rewritten, _ = substitute(expr, S, T, scope)
    @test rewritten == 2 * T + U
    @test rewritten(v) == 2 * T(v) + U(v)
    @test TermInterface.maketerm(Map, +, (2 * T, U), TermInterface.metadata(expr)) == rewritten
    @test first(substitute(expr, S, T, Relations())) === expr
end

@testset "Independent scalar actions share no implicit restriction" begin
    R, C = RealField(), ComplexField()
    real_action = VectorSpaceStructure(R, :independent_real)
    complex_action = VectorSpaceStructure(C, :independent_complex)
    V = Space(Space(:V), (real_action, complex_action))
    v = Point(V, :v)
    T = Map(:T, Hom(C, V, V))

    @test islinear(T, C)
    @test !islinear(T, R)
    @test !belongs(T, Hom(R, V, V))

    real_scaling = scalar_multiplication(V, real_action)
    complex_scaling = scalar_multiplication(V, complex_action)
    real_scaled, complex_scaled = real_scaling(2, v), complex_scaling(2, v)
    @test real_scaled != complex_scaled
    @test T(real_scaled).arguments == (T, real_scaled)
    @test T(complex_scaled) == complex_scaling(2, T(v))
end
