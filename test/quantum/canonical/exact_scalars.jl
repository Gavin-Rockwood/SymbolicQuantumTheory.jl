using Symbolics: Num, @variables, Symbolics
import SymbolicUtils

@testset "Positive rational powers in pair couplings" begin
    @variables x y z w d c α β
    facts = Relations(positive=(x, y, z, w, d, c))
    r, s = 2x/y, 2z/w
    combined = 4x*z/(y*w)
    for exponent in (1 // 4, 2 // 3)
        product = r^exponent*s^exponent
        @test isequal(simplify(product, facts), combined^exponent)
        @test isequal(simplify(r^exponent/s^exponent, facts), (w*x/(y*z))^exponent)
        @test isequal(simplify(product, Relations()), product)
    end
    p = 1 // 4
    @test isequal(simplify((x/y)^p * (x*y)^p, facts), sqrt(x))
    @test isone(simplify((x/y)^p * (y/x)^p, facts))
    weighted = d*x^p*z^p
    compact = simplify(weighted, facts)
    @test !isequal(compact, weighted)
    @test isequal(simplify(compact, facts), compact)
    symbolic = simplify(d*x^α*z^α, facts)
    @test !isequal(symbolic, d*x^α*z^α)
    @test isequal(simplify(symbolic, facts), symbolic)
    @test isequal(simplify(x^α/z^α, facts), (x/z)^α)
    nested = (x^α)^β
    quotient = x^α/x^β
    product = x^α*x^β
    for (input, expected) in ((nested, x^(α*β)), (quotient, x^(α-β)), (product, x^(α+β)))
        @test isequal(simplify(input, facts), expected)
        @test isequal(simplify(input, Relations()), input)
    end
    @test isequal(simplify((x^4)^(1 // 4), facts), x)
    @test isequal(simplify((x^3)^(2 // 3), facts), x^2)

    first_weight = -2x*z/(d*r^p*s^p)
    second_weight = -(8x*z + 8d*c)/(4d*r^p*s^p)
    function has_nested_ratio_or_float(value)
        raw = SymbolicQuantumTheory.scalar_raw(value)
        raw isa AbstractFloat && return true
        SymbolicUtils.iscall(raw) || return false
        arguments = SymbolicUtils.arguments(raw)
        if SymbolicUtils.operation(raw) === (^)
            base = first(arguments)
            power = SymbolicQuantumTheory.scalar_raw(last(arguments))
            if power isa Rational && denominator(power) > 1 &&
               SymbolicUtils.iscall(base) && SymbolicUtils.operation(base) === (/)
                return true
            end
        end
        return any(has_nested_ratio_or_float, arguments)
    end
    samples = Dict(x => 3.0, y => 4.0, z => 5.0, w => 6.0, d => 7.0, c => 8.0)
    value_at_sample(expr) = Symbolics.value(Symbolics.substitute(expr, samples; fold=Val(true)))
    for input in (first_weight, second_weight, -2x*z/(d*combined^p))
        actual = simplify(input, facts)
        @test !has_nested_ratio_or_float(actual)
        @test isequal(simplify(actual, facts), actual)
        @test value_at_sample(actual) ≈ value_at_sample(input)
        @test !has_nested_ratio_or_float(actual^2)
        @test !has_nested_ratio_or_float(simplify(actual^2, facts))
        @test value_at_sample(-actual) ≈ -value_at_sample(input)
    end
    @test isequal(simplify(first_weight, Relations()), first_weight)
    @test isequal(simplify(x/(x/y)^(2 // 3), facts), x^(1 // 3)*y^(2 // 3))
    @test isequal(simplify(x/(x/y)^(1 // 3), facts), x^(2 // 3)*y^(1 // 3))

    @algebra PositivePowerModes begin
        @operator a ad
        @adjoints a => ad
    end
    left, right = PositivePowerModes(:positive_left), PositivePowerModes(:positive_right)
    pair = left.a' * right.a
    h = -(8x*z) * (1/(2r^p)) * (1/(2s^p)) * (1/d) * pair
    reduced = simplify(h, facts)
    @test !has_nested_ratio_or_float(coefficient(reduced))
    @test value_at_sample(coefficient(reduced)) ≈ value_at_sample(first_weight)
    @test simplify(reduced, facts) == reduced
    reversed_weight = coefficient(simplify(-reduced, facts))
    @test isequal(reversed_weight, simplify(-first_weight, facts))
end

@testset "Exact canonical coefficients" begin
    @algebra ExactBoson begin
        @operator a A B F G S
        @derived N = a' * a
        @derived cosine = cos(N)
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @eigen F => exp(im * n)
            @eigen G => cos(n)
            @action a => sqrt(n) * fock(n - 1)
            @action S => sin(n) * fock(n)
        end
    end

    b1, b2 = ExactBoson(:exact_b1), ExactBoson(:exact_b2)
    ψ = b1.fock(2)
    joint = ψ * b2.fock(1)
    c, s = cos(Num(2)), sin(Num(2))
    weight = c^2 + s^2
    for state in (ψ, joint)
        @test simplify(c^2 * state + s^2 * state) == state
        @test simplify(weight * state) == state
        @test simplify(adjoint(weight * state)) == state'
        @test simplify(state' * (weight * state)) == 1
    end
    @test simplify(cos(b1.N) * ψ) == simplify(b1.cosine * ψ) == c * ψ
    @test simplify(cos(b1.N) * joint) == c * joint
    @test simplify(b1.G * ψ) == c * ψ
    @test simplify(b1.S * ψ) == s * ψ
    @test simplify(b1.F * ψ) == (c + im * s) * ψ
    @test ket_vector(simplify(b1.a * b1.fock(0))) == zero(b1.space)
    @test ket_vector(simplify(c^2 * ψ - c^2 * ψ)) == zero(b1.space)
    @test domain(simplify(c^2 * joint - c^2 * joint)) == domain(joint)
    @test codomain(simplify(c^2 * joint - c^2 * joint)) == codomain(joint)
    @test collect_coefficients(c^2 * b1.A + s^2 * b1.A) == b1.A
    @test collect_coefficients(c^2 * b1.A * b1.B + s^2 * b1.A * b1.B) == b1.A * b1.B
    @test collect_coefficients(weight * b1.A * b1.B + b1.B * b1.A) ==
          b1.A * b1.B + b1.B * b1.A
    @test simplify(weight * cos(b1.A)) == cos(b1.A)
    @test simplify(cos(b1.A); max_steps=0) == cos(b1.A)
    @test_throws ArgumentError simplify(weight * cos(b1.A); max_steps=0)
    @test simplify(weight * b1.N) == b1.N
    @test simplify(c * b1.N) == c * b1.N
    @test simplify(c * ψ) == c * ψ
    @variables θ
    @test simplify(substitute(cos(θ) * ψ, θ => Num(2))) == c * ψ

    H = HilbertSpace(:exact_guarded)
    D = dense_domain(H, VectorSpace(:exact_guarded_domain, ComplexField()))
    R = operator(Map(:R, Hom(D, H)))
    guarded = R * ket(:ψ, H)
    conditions = domain_conditions(generate_map(guarded))
    @test !isempty(conditions)
    @test domain_conditions(generate_map(simplify(weight * guarded))) == conditions
end

@testset "Scalar polynomial reduction leaves operator order intact" begin
    @variables α β
    H = HilbertSpace(:scalar_polynomial; dimension=2)
    A, B = operator(:A, H), operator(:B, H)
    weight = (α + β)^2 - α^2 - β^2
    factored = (A + B) * (A - B)
    expr = weight * factored
    @test isequal(coefficient(expr), weight)
    @test only(terms(expr)) === expr
    @test simplify(expr) == (2 * α * β) * factored

    ordered = A * B
    opposite = B * A
    @test collect_coefficients(weight * ordered + opposite) ==
          (2 * α * β) * ordered + opposite

    guarded_weight = α * (β / α)
    @test isequal(coefficient(simplify(guarded_weight * A)), guarded_weight)
    nonzero = Relations(; assumptions=(Assumption(α, Nonzero()),))
    @test simplify(guarded_weight * A, nonzero) == β * A
end

@testset "Collected quartic oscillator coefficient" begin
    @algebra QuarticScalarBoson begin
        @operator a
        @order a' a
        @commutators begin
            [a, a'] => 1
        end
    end
    @variables EC EJ
    a = QuarticScalarBoson.a
    phase = (2 * EC / EJ)^(1//4)
    potential = -EJ * power_series(cos(phase * (a' - a)); order=4)
    H4 = set_zero(simplify(expand(potential)), a, a'; order=4)
    weight = coefficient(only(terms(H4; proportional_to=a' * a)))
    @test isequal(weight, -EC - EJ * sqrt(2 * EC / EJ))
end
