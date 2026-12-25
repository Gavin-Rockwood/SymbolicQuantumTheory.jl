using LinearAlgebra: kron
using Symbolics: @variables, value

@testset "Factoring and evaluating held integrals" begin
    @variables t s a T h
    @algebra IntegralQubit HilbertSpace(:integral_qubit; dimension=2) begin
        @hermitian X Z
        @operator H(t)
        @basis z(n ∈ 0:1) begin
            @action X => z(1 - n)
            @eigen Z => 1 - 2n
        end
    end
    (; X, Z, H, z, space) = IntegralQubit
    unit = operator(identitymap(space))
    zero_operator = simplify(0 * X)
    Xmatrix, Zmatrix = [0 1; 1 0], [1 0; 0 -1]
    same_scalar(actual, expected) = isequal(simplify(actual - expected), 0)
    same_operator(actual, expected) =
        simplify(collect_coefficients(expand(actual - expected))) == zero_operator

    @testset "Fixed operators keep their sides" begin
        written = Z * X * Z
        @test factor_integrals(written) === written
        dependent = H(t) * Z * H(2t)
        held = integral(X * dependent * Z, t, (0, T))
        expected = X * integral(dependent, t, (0, T)) * Z
        @test factor_integrals(held) == expected
        @test evaluate_integrals(held) == expected
        abstract_pulse = integral(H(t), t, (0, T))
        @test factor_integrals(abstract_pulse) == abstract_pulse
        @test evaluate_integrals(abstract_pulse) == abstract_pulse

        held_word = integral(X * (t^2 * Z), t, (0, T))
        @test factor_integrals(held_word) == integral(t^2, t, (0, T)) * X * Z
        @test same_operator(evaluate_integrals(held_word), (T^3 / 3) * X * Z)
        @test !same_operator(evaluate_integrals(held_word), (T^3 / 3) * Z * X)
        @test same_operator(evaluate_integrals(factor_integrals(held_word)), evaluate_integrals(held_word))
        @test_throws ArgumentError factor_integrals(integral(X * (X + t * Z) * Z, t, (0, T)); max_terms=1)

        weighted = integral((im * t) * X, t, (0, 2))
        @test same_operator(evaluate_integrals(Z * weighted * X), 2im * Z * X * X)
        @test same_operator(evaluate_integrals((Z * weighted * X)'), -2im * X * X * Z)
        @test evaluate_integrals(exp(weighted)) == exp(2im * X)
        @test operator_matrix(evaluate_integrals(weighted^2), z) == -4 * [1 0; 0 1]

        other = IntegralQubit(:integral_second_qubit)
        joint = integral(t * X * other.Z, t, (0, 2))
        integrated = evaluate_integrals(joint)
        @test domain(integrated) == codomain(integrated) == Set((space, other.space))
        @test operator_matrix(integrated, (z, other.z)) == 2 * kron(Xmatrix, Zmatrix)
        joint_sum = integral((X + t * other.Z) * Z, t, (0, 2))
        @test operator_matrix(evaluate_integrals(joint_sum), (z, other.z)) ==
              2 * (kron(Xmatrix * Zmatrix, [1 0; 0 1]) + kron(Zmatrix, Zmatrix))
    end

    @testset "Scalar polynomials and local limits" begin
        @test same_scalar(evaluate_integrals(integral((2t + 3) * a, t, (a, T))),
                          a * T^2 - a^3 + 3a * T - 3a^2)
        @test evaluate_integrals(integral(t^2, t, (3, 1))) == -26 // 3
        @test evaluate_integrals(integral(t^50, t, (0, 1))) == 1 // 51
        @test_throws ArgumentError evaluate_integrals(integral((1 + t)^16, t, (0, 1)); max_terms=2)

        nested = integral(integral(t * s, s, (0, t)), t, (0, T))
        @test same_scalar(evaluate_integrals(nested), T^4 / 8)
        nested_operator = integral(integral((t * s) * X * Z, s, (0, t)), t, (0, T))
        @test same_operator(evaluate_integrals(nested_operator), (T^4 / 8) * X * Z)
        shadowed = integral(integral(t, t, (0, t)), t, (0, T))
        @test same_scalar(evaluate_integrals(shadowed), T^3 / 6)
        collision = substitute(integral(integral(a + s, s, (0, t)), t, (0, T)), Dict(a => s, T => 2))
        @test same_scalar(evaluate_integrals(collision), 2s + 4 // 3)

        nonpolynomial = integral(exp(-t^2), t, (0, T))
        @test evaluate_integrals(nonpolynomial) == nonpolynomial
        @test evaluate_integrals(integral(exp(-t^2) * X, t, (0, T))) == nonpolynomial * X

        guarded = integral(guarded_divide(t, h), t, (0, T))
        nonzero = Assumption(h, Nonzero())
        facts = Relations(assumptions=(nonzero,))
        @test nonzero in domain_conditions(evaluate_integrals(guarded))
        resolved = evaluate_integrals(guarded, facts)
        @test isequal(resolved, ((1 // 2) * T^2) / h)
        @test simplify(substitute(resolved, Dict(T => 3, h => 2))) == 9 // 4
        zero_width_guarded = substitute(guarded, Dict(T => 0))
        @test nonzero in domain_conditions(evaluate_integrals(zero_width_guarded))
        @test evaluate_integrals(zero_width_guarded, facts) == 0
        dependent_denominator = integral(guarded_divide(1, t), t, (-1, 1))
        @test evaluate_integrals(dependent_denominator) == dependent_denominator
    end

    @testset "Closed second-order corrections for a two-axis drive" begin
        U = propagator(X + t * Z, (0, T); time=t)
        D = dyson(U; order=2)
        M = magnus(U; order=2, generator=true)
        first = (-im * T) * X + (-im * T^2 / 2) * Z
        omega_second = (T^3 / 12) * commutator(X, Z)
        dyson_second = ((-1 // 2) * T^2) * X^2 + ((-1 // 6) * T^3) * X * Z +
                       ((-1 // 3) * T^3) * Z * X + ((-1 // 8) * T^4) * Z^2
        @test evaluate_integrals(D) == unit + first + dyson_second
        @test same_operator(evaluate_integrals(M), first + omega_second)
        @test same_operator(evaluate_integrals(factor_integrals(D)), evaluate_integrals(D))
        @test same_operator(evaluate_integrals(factor_integrals(M)), evaluate_integrals(M))
        @test evaluate_integrals(magnus(U; order=2)) == exp(evaluate_integrals(M))

        evaluate_matrix(expr, duration) = operator_matrix(substitute(expr, Dict(T => duration)), z)
        for duration in (1 // 2, 3 // 4)
            d = duration
            first_matrix = -im * (d * Xmatrix + (d^2 / 2) * Zmatrix)
            commutator_matrix = Xmatrix * Zmatrix - Zmatrix * Xmatrix
            @test evaluate_matrix(evaluate_integrals(M), d) == first_matrix + (d^3 / 12) * commutator_matrix
            second_matrix = -(d^2 / 2) * Xmatrix^2 - (d^3 / 6) * Xmatrix * Zmatrix -
                            (d^3 / 3) * Zmatrix * Xmatrix - (d^4 / 8) * Zmatrix^2
            @test evaluate_matrix(evaluate_integrals(D), d) == [1 0; 0 1] + first_matrix + second_matrix
        end

        symbolic_hbar = propagator(X + t * Z, (0, T); time=t, hbar=h)
        fixed_hbar = propagator(X + t * Z, (0, T); time=t, hbar=2)
        generator(U) = evaluate_integrals(magnus(U; order=2, generator=true))
        late_hbar = substitute(generator(symbolic_hbar), Dict(h => 2))
        concrete_entry(entry) = complex(value(real(entry)), value(imag(entry)))
        actual = map(concrete_entry, evaluate_matrix(late_hbar, 1 // 2))
        expected = map(concrete_entry, evaluate_matrix(generator(fixed_hbar), 1 // 2))
        @test actual ≈ expected
    end
end

@testset "Exact polynomial harmonics" begin
    @variables t s phase ω ν a b h
    sqt = SymbolicQuantumTheory
    function numerical(x::Number, replacements=Dict())
        parts = complex(substitute(real(x), replacements), substitute(imag(x), replacements))
        return sqt.fold_numerical_scalar(parts)
    end
    # Explicit antiderivatives of polynomial powers times exp(ikt).
    primitive0(t, k) = exp(im * k * t) / (im * k)
    primitive1(t, k) = exp(im * k * t) * (t / (im * k) + 1 / k^2)
    primitive2(t, k) = exp(im * k * t) * (t^2 / (im * k) + 2t / k^2 + 2im / k^3)
    primitive3(t, k) = exp(im * k * t) * (t^3 / (im * k) + 3t^2 / k^2 + 6im * t / k^3 - 6 / k^4)
    difference(f, a, b, k) = f(b, k) - f(a, k)

    @testset "Signed endpoints, phase, and polynomial powers" begin
        exact_endpoint = evaluate_integrals(integral(cos(t), t, (0, 1 // 3)))
        @test exact_endpoint isa Number && !sqt.is_concrete_scalar(exact_endpoint)
        @test numerical(exact_endpoint) ≈ sin(1 / 3)

        waveform = (t^2 + 2t - 3) * cos(2t + phase) + t * sin(2t + phase) +
                   (1 - 2im) * exp(-3im * t)
        closed = evaluate_integrals(integral(waveform, t, (a, b)))
        @test closed isa Number
        for (lower, upper, φ) in ((-0.27, 1.32, 0.41), (1.32, -0.27, -0.6), (0.31, 0.31, -0.4))
            v0 = difference(primitive0, lower, upper, 2)
            v1 = difference(primitive1, lower, upper, 2)
            v2 = difference(primitive2, lower, upper, 2)
            expected = real(exp(im * φ) * (v2 + 2v1 - 3v0)) + imag(exp(im * φ) * v1) +
                       (1 - 2im) * difference(primitive0, lower, upper, -3)
            actual = numerical(closed, Dict(a => lower, b => upper, phase => φ))
            @test isapprox(actual, expected; atol=1e-11)
        end

        product = integral((1 + t) * t^2 * sin(3t + phase) * cos(3t), t, (a, b))
        lower, upper, φ = 0.28, 1.43, 0.37
        alternating = difference(primitive2, lower, upper, 6) + difference(primitive3, lower, upper, 6)
        constant = (upper^3 - lower^3) / 3 + (upper^4 - lower^4) / 4
        expected_product = (imag(exp(im * φ) * alternating) + sin(φ) * constant) / 2
        @test numerical(evaluate_integrals(product), Dict(a => lower, b => upper, phase => φ)) ≈
            expected_product atol=1e-11

        # Integrate the Taylor terms independently at higher precision to
        # check a large degree with mixed exact and floating-point bounds.
        high_degree, high_carrier, upper = 30, 48, 0.91
        coefficient = complex(big"1.0", big"0.0")
        series = zero(coefficient)
        for n in 0:220
            power = high_degree + n + 1
            series += coefficient * big(upper)^power / power
            coefficient *= im * big(high_carrier) / (n + 1)
        end
        high = integral(t^high_degree * cos(high_carrier * t), t, (0, upper))
        @test numerical(evaluate_integrals(high)) ≈ Float64(real(series)) atol=1e-11

        nested = integral(exp(-2im * t) * integral(exp(2im * s), s, (a, t)), t, (a, b))
        nested_closed = evaluate_integrals(nested)
        @test nested_closed isa Number
        for (lower, upper) in ((0.37, 2.49), (2.49, 0.37))
            expected = ((upper - lower) - exp(2im * lower) *
                        difference(primitive0, lower, upper, -2)) / (2im)
            actual = numerical(nested_closed, Dict(a => lower, b => upper))
            @test isapprox(actual, expected; atol=1e-11)
        end
    end

    @testset "Frequency cancellation, assumptions, and unsupported cases" begin
        oscillation = integral(t * cos(ω * t + phase), t, (a, b))
        @test evaluate_integrals(oscillation) == oscillation
        zero_frequency = substitute(integral(cos(ω * t), t, (0, b)), Dict(ω => 0))
        @test isequal(evaluate_integrals(zero_frequency), b)
        facts = Relations(assumptions=(Assumption(ω, Nonzero()),))
        real_harmonic = evaluate_integrals(integral(t * cos(ω * t), t, (0, b)), facts)
        @test real_harmonic isa Number && iszero(imag(real_harmonic))
        closed = evaluate_integrals(oscillation, facts)
        @test closed isa Number
        for frequency in (-2.3, 0.8)
            expected = real(exp(0.37im) * difference(primitive1, 0.21, 1.87, frequency))
            actual = numerical(closed, Dict(ω => frequency, a => 0.21, b => 1.87, phase => 0.37))
            @test isapprox(actual, expected; atol=1e-11)
        end
        static = evaluate_integrals(substitute(oscillation, Dict(ω => 0)))
        actual = numerical(static, Dict(a => 0.21, b => 1.87, phase => 0.37))
        @test actual ≈ cos(0.37) * (1.87^2 - 0.21^2) / 2
        zero_fact = Relations(assumptions=(Assumption(ω, Not(Nonzero())),))
        under_zero_fact = evaluate_integrals(oscillation, zero_fact)
        @test under_zero_fact isa Number
        @test numerical(under_zero_fact, Dict(a => 0.21, b => 1.87, phase => 0.37)) ≈ actual

        cancellation = integral(t^2 * (cos(ω * t)^2 + sin(ω * t)^2), t, (1 // 3, 4 // 3))
        @test numerical(evaluate_integrals(cancellation)) ≈ 7 / 9
        unknown_sum = integral(exp(-im * ω * t) * exp(-im * ν * t), t, (a, b))
        separate_facts = Relations(assumptions=(Assumption(ω, Nonzero()), Assumption(ν, Nonzero())))
        @test evaluate_integrals(unknown_sum, separate_facts) == unknown_sum
        sum_fact = Relations(positive=(ω + ν,))
        resolved_sum = evaluate_integrals(unknown_sum, sum_fact)
        @test resolved_sum isa Number
        sampled_sum = numerical(resolved_sum, Dict(a => 0.21, b => 1.87, ω => 1.2, ν => 0.9))
        @test sampled_sum ≈ difference(primitive0, 0.21, 1.87, -2.1)
        cancelled = evaluate_integrals(substitute(unknown_sum, Dict(ν => -ω)))
        @test numerical(cancelled, Dict(a => 0.21, b => 1.87)) ≈ 1.66

        for held in (integral(cos(t^2 + phase), t, (a, b)),
                     integral(exp(-t) * sin(t), t, (a, b)))
            @test evaluate_integrals(held) == held
        end
        @test_throws r"max_terms" evaluate_integrals(integral((t + sin(t))^8, t, (0, 1)); max_terms=10)

        nonzero = Assumption(h, Nonzero())
        guarded = integral(guarded_divide(cos(t + phase), h), t, (0, 1))
        @test nonzero in domain_conditions(evaluate_integrals(guarded))
        resolved = evaluate_integrals(guarded, Relations(assumptions=(nonzero,)))
        @test numerical(resolved, Dict(h => 2, phase => 0.4)) ≈ (sin(1.4) - sin(0.4)) / 2
        domain_barrier = integral(guarded_divide(sin(t), t), t, (-1, 1))
        @test evaluate_integrals(domain_barrier) == domain_barrier

        rational_phase = integral(cos(t / h)^2 + sin(t / h)^2, t, (0, 1))
        @test isequal(evaluate_integrals(rational_phase), rational_phase)
        @test evaluate_integrals(rational_phase, Relations(positive=(h,))) == 1
    end

    @testset "Operator-valued evolution and near resonance" begin
        @algebra HarmonicIntegralSpin HilbertSpace(:harmonic_integral_spin; dimension=2) begin
            @hermitian X Z
        end
        spin = HarmonicIntegralSpin
        (; X, Z) = spin
        x = [0.0 1.0; 1.0 0.0]
        z = [1.0 0.0; 0.0 -1.0]
        operators = Dict(X => x, Z => z)
        lower, upper, carrier, φ = 0.23, 1.41, 2.0, 0.37
        pulse = propagator(Z + cos(carrier * t + φ) * X, (lower, upper); time=t)
        generator = evaluate_integrals(magnus(pulse; order=2, generator=true))
        m0 = real(exp(im * φ) * difference(primitive0, lower, upper, carrier))
        moment = real(exp(im * φ) * difference(primitive1, lower, upper, carrier))
        m1 = moment - (lower + upper) / 2 * m0
        expected = -im * ((upper - lower) * z + m0 * x) + m1 * (z * x - x * z)
        @test compile(generator, spin, operators)() ≈ expected atol=1e-11
        @test compile(exp(generator), spin, operators)() ≈ exp(expected) atol=1e-11

        δ = 1e-8
        template = integral(t^2 * cos(δ * t + φ), t, (lower, b))
        near = substitute(template, Dict(b => upper))
        reduced = @test_logs (:warn, r"loss of precision") match_mode=:any evaluate_integrals(near)
        @test reduced == near
        wide = substitute(template, Dict(b => 4 / δ))
        @test isequal(only(near.arguments).index, only(wide.arguments).index)
        @test evaluate_integrals(wide) isa Number
        for siblings in (near + wide, wide + near)
            kept = @test_logs (:warn, r"loss of precision") match_mode=:any evaluate_integrals(siblings)
            @test kept == siblings
        end
        if Base.get_extension(sqt, :SymbolicQuantumTheoryTsit5Ext) !== nothing
            # At this detuning, extra precision keeps the independent
            # antiderivative accurate even though Float64 is ill-conditioned.
            reference = Float64(real(exp(im * big(φ)) *
                                     difference(primitive2, big(lower), big(upper), big(δ))))
            plan = compile(reduced * X, spin, operators; integrator=(; abstol=1e-13, reltol=1e-12))
            @test plan() ≈ reference * x atol=1e-10
        end
    end
end
