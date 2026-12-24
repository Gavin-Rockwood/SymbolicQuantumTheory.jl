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

        nonpolynomial = integral(sin(t), t, (0, T))
        @test evaluate_integrals(nonpolynomial) == nonpolynomial
        @test evaluate_integrals(integral(sin(t) * X, t, (0, T))) == nonpolynomial * X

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
