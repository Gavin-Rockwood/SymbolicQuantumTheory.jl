using Symbolics: @variables, Num, Symbolics
using SymbolicUtils: arguments, isconst, operation, unwrap_const

function exact_function_argument(coefficient, f)
    @test coefficient isa Num
    node = Symbolics.value(coefficient)
    @test operation(node) === f
    arg = only(arguments(node))
    return isconst(arg) ? unwrap_const(arg) : arg
end

@testset "Lazy canonical operator functions" begin
    @algebra FunctionSpin HilbertSpace(:function_spin; dimension=2) begin
        @operator Z :unitary :hermitian
        @operator X :unitary :hermitian
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => z(1 - n)
        end
    end
    spin, other = FunctionSpin(:function_q1), FunctionSpin(:function_q2)
    A, B = spin.Z, spin.X
    ψ = spin.z(0)
    @variables θ

    for f in (cos, sin, exp)
        value = f(θ * A)
        @test value.method === f
        @test only(value.arguments) == θ * A
        @test value.algebra === A.algebra
        @test domain(value) == codomain(value) == Set((spin.space,))
        @test quantum_role(value) === :operator
        @test simplify(value) == value
        @test value' == value
        @test substitute(value, A => B) == f(θ * B)
        @test simplify(value * ψ) == f(θ) * ψ
        @test isequal(simplify(spin.z(1)' * value * spin.z(1)), f(-θ))
        latex = repr(MIME"text/latex"(), value)
        @test startswith(latex, raw"$$") && endswith(latex, raw"$$")
        @test occursin(raw"\hat{\mathrm{Z}}", latex)
        @test_throws ArgumentError f(ψ)
        @test_throws ArgumentError f(ψ')
    end
    @test exp(im * θ * A)' == exp(-im * θ * A)
    @test simplify(cos(0 * A)) == operator(identitymap(spin.space))
    joint_state = other.z(0) * ψ
    joint_exp = simplify(exp(A) * other.z(0) * ψ)
    @test exact_function_argument(coefficient(joint_exp), exp) === 1
    @test joint_exp == coefficient(joint_exp) * joint_state
    @test domain(cos(A * other.Z)) == codomain(cos(A * other.Z)) == Set((spin.space, other.space))
    @test_throws DimensionMismatch cos(A) * other.z(0)
    M = [1 2; 2 -1]
    identity_matrix = [1 0; 0 1]
    polynomial = expand(power_series(cos(A + 2 * B); order=4))
    @test operator_matrix(polynomial, spin.z) ==
          identity_matrix - (1 // 2) * M^2 + (1 // 24) * M^4
end

@testset "Ordered Taylor expansion of operator functions" begin
    @algebra SeriesAlphabet begin
        @operator A B
    end
    A, B = SeriesAlphabet.A, SeriesAlphabet.B
    identity_operator = operator(identitymap(SeriesAlphabet.space))
    square = A * A
    cube = A * A * A
    @test power_series(exp(A); order=0) == identity_operator
    @test power_series(cos(A); order=0) == identity_operator
    zero_sine = power_series(sin(A); order=0)
    @test domain(zero_sine) == codomain(zero_sine) == domain(A)
    @test simplify(zero_sine) == simplify(0 * A)
    @test power_series(exp(A); order=3) ==
          identity_operator + A + (1//2) * square + (1//6) * cube
    @test simplify(power_series(sin(A); order=4)) ==
          simplify(A - (1//6) * cube)
    @test simplify(power_series(cos(A); order=3)) ==
          simplify(identity_operator - (1//2) * square)

    argument = A + B
    compound = power_series(exp(argument); order=2)
    @test compound == identity_operator + argument + (1//2) * (argument * argument)
    @test compound.algebra === A.algebra
    @test expand(compound) == identity_operator + A + B +
          (1//2) * (A * A) + (1//2) * (A * B) + (1//2) * (B * A) + (1//2) * (B * B)
    target = cos(A)
    expr = target * B + sin(B) * target
    chosen = power_series(target; order=2)
    @test power_series(expr; order=2, at=target) == chosen * B + sin(B) * chosen
    @test power_series(expr; order=2, at=exp(B)) === expr
    @test power_series(expr; order=2, at=exp(B), simplify_expanded=true) === expr

    @variables series_scale
    facts = Relations(equations=(Equation(QExpr(series_scale), 2),))
    scaled_target = sin(series_scale * A)
    @test power_series(scaled_target; order=1, facts) == series_scale * A
    @test power_series(scaled_target; order=1, simplify_expanded=true, facts) == 2 * A
    combined = scaled_target * B + sin(B) * scaled_target
    @test power_series(combined; order=1, at=scaled_target, simplify_expanded=true, facts) ==
          2 * A * B + sin(B) * (2 * A)
    @test_throws "max_terms" power_series(scaled_target; order=1, max_terms=1, simplify_expanded=true, facts)
    @test_throws ArgumentError power_series(expr; order=2)
    @test_throws ArgumentError power_series(expr; order=2, at=A)
    @test_throws ArgumentError power_series(cos(A); order=-1)
    @test_throws ArgumentError power_series(exp(A); order=true)
    @test_throws ArgumentError power_series(exp(A); order=6, max_terms=1)
    @test_throws ArgumentError power_series(sin(A); order=1, max_terms=0)

    x, y = SeriesAlphabet(:series_x), SeriesAlphabet(:series_y)
    joint_word = x.A * y.B
    joint = power_series(exp(joint_word); order=2)
    @test domain(joint) == codomain(joint) == domain(joint_word)
    @test length(joint.arguments) == 3
    @test joint.arguments[2] == joint_word
    @test joint.arguments[3] == (1//2) * (joint_word * joint_word)
end

@testset "Operator functions on the Fock domain" begin
    @algebra FunctionBoson begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end
    @variables θ
    state = FunctionBoson.fock(2)
    phase = exp(im * θ * FunctionBoson.N)
    @test simplify(phase * state) == (cos(2 * θ) + im * sin(2 * θ)) * state

    b1 = FunctionBoson(:b1)
    number_word = b1.a' * b1.a
    named_state = b1.fock(2)
    vacuum = b1.fock(0)
    @testset "Exact eigenstate function coefficients" begin
        exact_cosine = simplify(cos(number_word) * named_state)
        @test exact_function_argument(coefficient(exact_cosine), cos) === 2
        @test exact_cosine == coefficient(exact_cosine) * named_state
        @test simplify(exact_cosine) == exact_cosine
        latex = repr(MIME"text/latex"(), exact_cosine)
        @test occursin(raw"\cos", latex)
        @test occursin(raw"\lvert{2}\rangle_{\mathrm{b1}}", latex)
        for f in (sin, exp)
            exact = simplify(f(number_word) * named_state)
            @test exact_function_argument(coefficient(exact), f) === 2
            @test exact == coefficient(exact) * named_state
        end
        rational = simplify(cos((3 // 4) * number_word) * named_state)
        @test exact_function_argument(coefficient(rational), cos) === 3 // 2
        @test simplify(cos(number_word) * vacuum) == vacuum
        @test simplify(exp(number_word) * vacuum) == vacuum
        zero_sine = simplify(sin(number_word) * vacuum)
        @test quantum_role(zero_sine) === :ket
        @test ket_vector(zero_sine) == zero(b1.space)
        for f in (cos, sin, exp)
            numeric = coefficient(simplify(f(2.0 * number_word) * named_state))
            @test numeric isa AbstractFloat
            @test numeric == f(4.0)
        end
    end

    displacement_argument = FunctionBoson.a + FunctionBoson.a'
    expanded = expand(power_series(cos(displacement_argument); order=2))
    @test length(terms(expanded)) == 5
    @test coefficient.(terms(expanded)) == [1, -1//2, -1//2, -1//2, -1//2]
    whole_matrix = operator_matrix(expanded, FunctionBoson.fock; labels=0:1)
    @test map(SymbolicQuantumTheory.basis_reduce, whole_matrix) == [1//2 0; 0 -1//2]
    for (n, expected) in ((0, 1//2), (1, -1//2))
        ket = FunctionBoson.fock(n)
        diagonal = sum(term -> simplify(ket' * simplify(term * ket)), terms(expanded))
        @test isequal(SymbolicQuantumTheory.basis_reduce(diagonal), expected)
    end
end

@testset "Formal oscillator Hamiltonians" begin
    @algebra HamiltonianBoson begin
        @operator a
        @hermitian @unitary Z
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end

    a, b, c = (HamiltonianBoson(name) for name in (:ham_a, :ham_b, :ham_c))
    @variables η
    xa, xb, xc = map(site -> site.a' - site.a, (a, b, c))
    potentials = map(x -> power_series(cos(η * x); order=3), (xa, xb, xc))
    H = sum(potentials) + 2 * xa * (3 * xc) + xb * xc
    reduced = simplify(H)
    @test reduced != H
    @test quantum_role(reduced) === :operator
    @test quantum_role(simplify(first(potentials))) === :operator
    @test simplify(reduced) == reduced
    @test domain(reduced) == codomain(reduced) == Set((a.space, b.space, c.space))
    expanded = expand(H)
    @test expanded != H
    @test simplify(simplify(expanded)) == simplify(expanded)
    @test simplify(2 * a.a' * operator(identitymap(a.space)) * (3 * a.a)) == 6 * a.N
    @test collect_coefficients(2 * a.a' + 3 * a.a') == 5 * a.a'
    @test simplify(a.a' + a.Z * a.Z) == a.a' + operator(identitymap(a.space))
    @test simplify(2 * a.a' * operator(identitymap(b.space))) ==
          2 * a.a' * operator(identitymap(b.space))
    @test_throws ArgumentError generate_map(a.a')

    @algebra NumberOnlyBoson begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
        end
    end
    @test simplify(2 * NumberOnlyBoson.N) == 2 * NumberOnlyBoson.N
    @test_throws ArgumentError simplify(NumberOnlyBoson.a' + NumberOnlyBoson.N)
    Hspace = a.space
    D = dense_domain(Hspace, VectorSpace(:ham_core, ComplexField()))
    restricted = operator(Map(:R, Hom(D, Hspace)))
    @test_throws ArgumentError simplify(a.a' * restricted)
end

@testset "Canonical integer powers" begin
    @algebra PowerMode begin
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

    left, right = PowerMode(:power_left), PowerMode(:power_right)
    a, b = left.a, right.B
    Ileft, Iright = operator(identitymap(left.space)), operator(identitymap(right.space))
    @test a^0 == Ileft
    @test a^1 === a
    @test a^3 == a*a*a
    @test (a')^3 == a'*a'*a'
    @test simplify((a')^2 * left.fock(0)) == sqrt(Num(2)) * left.fock(2)
    @test (a'*a)^2 == a'*a*a'*a
    @test simplify((a'*a)^2) == (a')^2*a^2 + a'*a
    @test (a + a')^2 == (a + a')*(a + a')
    @test expand((a + a')^2) == a^2 + a*a' + a'*a + (a')^2
    @test (a*b)^0 == Ileft*Iright
    @test (a+b)^0 == Ileft*Iright
    @test ((a*b)^2).arguments == (a,b,a,b)
    @test (a^3).algebra === a.algebra
    @test keep_only(a + 2*a^2 + a^3, a; order=2) == 2*a^2

    @test QExpr(2)^0 == QExpr(1)
    @test simplify(QExpr(2)^3) == 8
    for degree in (-2, true, 2.0, 1//2)
        @test_throws ArgumentError a^degree
    end
    @test_throws ArgumentError a^-1
    @test_throws ArgumentError left.fock(0)^2
    D = dense_domain(left.space, VectorSpace(:power_core, ComplexField()))
    restricted = operator(Map(:R, Hom(D, left.space)))
    @test_throws ArgumentError restricted^0
    @test_throws ArgumentError restricted^2
end

@testset "Symbolic canonical powers" begin
    @algebra SymbolicPowerMode begin
        @operator a B
        @basis fock(n ∈ ℕ₀) begin
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end

    @variables θ η
    left, right = SymbolicPowerMode(:formal_power_left), SymbolicPowerMode(:formal_power_right)
    a, b = left.a, right.B
    power = a^θ
    @test power.method === (^)
    @test power.arguments == (a, QExpr(θ))
    @test power.algebra === a.algebra
    @test quantum_role(power) === :operator
    @test domain(power) == codomain(power) == domain(a)
    @test domain((a*b)^θ) == codomain((a*b)^θ) == Set((left.space, right.space))
    @test a^Num(3) == a^3
    @test a^Num(0) == a^0
    @test a^Num(1) === a
    @test (a^Num(1//2)).method === (^)
    @test_throws ArgumentError a^Num(-1)
    @test substitute(power, θ => η) == a^η
    @test substitute(power, θ => 3) == a^3
    @test substitute(power, θ => 0) == a^0
    @test substitute(power, θ => 1//2) == a^Num(1//2)
    @test substitute(power, Dict(a => b, θ => 3)) == b^3
    @test substitute(power, a => b) == b^θ
    @test expand(sum(a^θ, θ, 0:2)) == a^0 + a + a^2
    power_sum = expand(sum(a' * a^θ, θ, 0:2))
    @test power_sum == a'*a^0 + a'*a + a'*a^2
    @test last(power_sum.arguments).arguments == (a', a, a)
    @test power_sum.algebra === a.algebra
    @test expand(sum((a^θ)^θ, θ, 0:2)) == a^0 + a + a^4
    @test set_zero(power, θ) == a^0
    @test simplify(power) === power
    @test simplify(power * left.fock(0)) == power * left.fock(0)
    @test expand((power + a) * a) == power*a + a^2
    @test power' == adjoint(power; auto=false)
    @test_throws ArgumentError generate_map(power)
    @test_throws ArgumentError power_series(power; order=2)
    @test_throws ArgumentError left.fock(0)^θ
end
