using Test
using LinearAlgebra: I, norm
using Symbolics: @variables
using SymbolicQuantumTheory

@testset "Fer factorization" begin
    @variables t g stop ħ
    @algebra FerSpin HilbertSpace(:fer_spin; dimension=2) begin
        @operator X :hermitian
        @operator Y :hermitian
        @operator Z :hermitian
        @operator B(t) :hermitian
        @commutators begin
            [X, Y] => 2im * Z
            [Y, Z] => 2im * X
            [Z, X] => 2im * Y
        end
    end
    spin = FerSpin
    x = ComplexF64[0 1; 1 0]
    y = ComplexF64[0 -im; im 0]
    z = ComplexF64[1 0; 0 -1]
    operators = Dict(spin.X => x, spin.Y => y, spin.Z => z)
    unit = Matrix{ComplexF64}(I, 2, 2)
    zero_matrix() = zeros(ComplexF64, 2, 2)
    left, right = 1//4, 1
    span = right - left
    s = t - left
    H = g * (spin.X + s * spin.Y + s^2 * spin.Z)
    pulse = propagator(H, (left, right); time=t)

    @testset "Commuting, order, and zero cases" begin
        commuting = propagator((1 + t) * spin.Z, (left, right); time=t)
        single = fer(commuting; order=4)
        @test single.method === exp
        exact = exp((-im * (span + (right^2 - left^2)/2)) * z)
        @test compile(evaluate_integrals(single), spin, operators)() ≈ exact atol=1e-11
        static = fer(propagator(spin.X, (left, right); time=t); order=4)
        @test static.method === exp
        @test compile(static, spin, operators)() ≈ exp((-im * span) * x) atol=1e-11

        zero = fer(pulse; order=0)
        @test compile(zero, spin, operators)() == unit
        @test fer(propagator(H, (left, left); time=t); order=4) == zero
        @test_throws ArgumentError fer(propagator(H, (left, right); time=t, hbar=ħ); order=0)
        @test_throws ArgumentError fer(spin.X; order=1)
        @test_throws ArgumentError fer(pulse * pulse; order=2)
        @test_throws ArgumentError fer(pulse; order=-1)
        @test_throws ArgumentError fer(pulse; order=1.5)
        @test_throws ArgumentError fer(pulse; max_terms=0)
        @test_throws r"max_terms" fer(pulse; order=4, max_terms=1)
    end

    @testset "Opaque operators retain bound time and endpoint" begin
        opaque = propagator(spin.B(t), (left, stop); time=t)
        formal = fer(opaque; order=2)
        @test formal.method === (*) && length(formal.arguments) == 2
        @test free_indices(formal) == Set((stop,))
        bound = substitute(formal, stop => right)
        @test isempty(free_indices(bound))
        @test bound == fer(propagator(spin.B(t), (left, right); time=t); order=2)
        @test_throws r"max_terms" fer(opaque; order=32, max_terms=128)
    end

    @testset "Signed ramp with non-unit hbar" begin
        hbar = 3 // 2
        ramp = spin.X + s * spin.Z
        F1 = (-im / hbar) * (span * x + span^2/2 * z)
        F2 = (span^3 / (12hbar^2)) * (x*z - z*x)
        for (a, b, sign) in ((left, right, 1), (right, left, -1))
            held = propagator(ramp, (a, b); time=t, hbar)
            gate = compile(evaluate_integrals(fer(held; order=2)), spin, operators)()
            @test gate ≈ exp(sign * F1) * exp(sign * F2) atol=1e-11
        end
    end

    @testset "Re-expansion agrees with Dyson through degree four" begin
        order = 4
        factorization = fer(pulse; order)
        @test factorization.method === (*)
        factors = factorization.arguments
        @test length(factors) == 3
        @test all(factor -> factor.method === exp, factors)

        # Recover each generator's polynomial coefficients from five samples
        # and independently multiply exponential power series in written order.
        nodes = [-2.0, -1.0, 0.0, 1.0, 2.0]
        vandermonde = [value^degree for value in nodes, degree in 0:order]
        identity_series = [unit, [zero_matrix() for _ in 1:order]...]
        multiply_series(A, B) = [sum(A[j+1] * B[degree-j+1] for j in 0:degree)
                                  for degree in 0:order]
        factor_series = map(factors) do factor
            generator = evaluate_integrals(only(factor.arguments); max_terms=32_768)
            evaluate = compile(generator, spin, operators; free_parameters=(g,))
            samples = permutedims(hcat((vec(evaluate(value)) for value in nodes)...))
            coefficients = vandermonde \ samples
            polynomial = [reshape(coefficients[j, :], 2, 2) for j in 1:order+1]
            @test norm(first(polynomial)) < 1e-12
            power, series = identity_series, copy(identity_series)
            for k in 1:order
                power = multiply_series(power, polynomial)
                series += power / factorial(k)
            end
            return series
        end
        actual = foldl(multiply_series, factor_series; init=identity_series)

        # Dyson coefficient D_n is the integral of G_H D_{n-1}. Work in
        # monomials of the elapsed time, with explicit Pauli matrices.
        drive = (-im*x, -im*y, -im*z)
        elapsed_polynomial = [unit]
        dyson_series = [unit]
        for _ in 1:order
            integrated = [zero_matrix() for _ in 1:(length(elapsed_polynomial) + length(drive))]
            for (i, coefficient) in pairs(elapsed_polynomial), (j, rate) in pairs(drive)
                power = i + j - 1
                integrated[power+1] += rate * coefficient / power
            end
            elapsed_polynomial = integrated
            push!(dyson_series, sum(integrated[j] * span^(j-1) for j in eachindex(integrated)))
        end
        for degree in 0:order
            @test actual[degree+1] ≈ dyson_series[degree+1] atol=1e-10
        end
        backward = foldl(multiply_series, reverse(factor_series); init=identity_series)
        @test norm(backward[4] - dyson_series[4]) > 1e-3
        first_two = multiply_series(factor_series[1], factor_series[2])
        @test norm(first_two[5] - dyson_series[5]) > 1e-8
    end

    @testset "Procedure replay" begin
        @procedure recipe begin
            @step propagator (left, stop) time=t
            @step fer order=2
            @step evaluate_integrals
        end
        buffer = IOBuffer()
        save_procedure(buffer, recipe)
        seekstart(buffer)
        replay = load_procedure(buffer; bindings=(; left, stop, t))
        expected, _ = recipe(H)
        restored, history = replay(H)
        @test restored isa QExpr && isequal(restored, expected)
        @test map(step -> step.operation, history.steps) == [propagator, fer, evaluate_integrals]
    end

    if Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryTsit5Ext) !== nothing
        @testset "Live Gaussian envelope and endpoint" begin
            a = 0.31
            envelope(time) = exp(-((time - 0.41) / 0.24)^2)
            driven = propagator(g * (spin.X + envelope(t) * spin.Z), (a, stop); time=t)
            options = (; abstol=1e-12, reltol=1e-10)
            factorization = fer(driven; order=4)
            plan = compile(factorization, spin, operators;
                           free_parameters=(stop, g), integrator=options)
            fixed = compile(factorization, spin, operators; parameters=Dict(stop => 0.77),
                            free_parameters=(g,), integrator=options)
            @test !isempty(plan.integrals) && isempty(fixed.integrals)
            @test fixed(0.18) ≈ plan(0.77, 0.18) atol=1e-10
            first_order = compile(fer(driven; order=1), spin, operators;
                            free_parameters=(stop, g), integrator=options)
            for (b, strength) in ((0.77, 0.18), (0.64, 0.11))
                steps = 512
                dt = (b - a) / steps
                reference = foldl(0:steps-1; init=unit) do accumulated, j
                    midpoint = a + (j + 0.5) * dt
                    H_matrix = strength * (x + envelope(midpoint) * z)
                    return exp((-im * dt) * H_matrix) * accumulated
                end
                gate = plan(b, strength)
                @test norm(gate - reference) < norm(first_order(b, strength) - reference)
                @test norm(gate - reference) < 1e-6
                @test gate' * gate ≈ unit atol=1e-10
            end
            @test plan(a, 0.12) ≈ unit atol=1e-11
        end
    end
end
