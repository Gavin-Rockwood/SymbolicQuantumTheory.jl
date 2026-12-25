using Test
using LinearAlgebra: I
using Symbolics: @variables
using SymbolicQuantumTheory

# Integrate the Dyson recurrence in a matrix polynomial basis, then take
# the graded logarithm of that matrix series.
function polynomial_dyson_log(drive, duration, order)
    dimension = size(first(drive), 1)
    zero_matrix() = zeros(ComplexF64, dimension, dimension)
    polynomial = [Matrix{ComplexF64}(I, dimension, dimension)]
    coefficients = Matrix{ComplexF64}[]
    for degree in 1:order
        rate = [zero_matrix() for _ in 1:(length(drive) + length(polynomial) - 1)]
        for (i, G) in pairs(drive), (j, D) in pairs(polynomial)
            rate[i + j - 1] += G * D
        end
        polynomial = [zero_matrix(), (rate[i] / i for i in eachindex(rate))...]
        push!(coefficients, sum(polynomial[i] * duration^(i - 1) for i in eachindex(polynomial)))
    end
    power = copy(coefficients)
    log_series = [zero_matrix() for _ in 1:order]
    for k in 1:order
        for degree in k:order
            log_series[degree] += (isodd(k) ? 1 : -1) * power[degree] / k
        end
        power = map(1:order) do degree
            sum((power[j] * coefficients[degree - j] for j in k:(degree - 1)); init=zero_matrix())
        end
    end
    return log_series
end

@testset "Graded Magnus recurrence" begin
    @variables t final_time
    @algebra GradedMagnusSpin HilbertSpace(:graded_magnus_spin; dimension=2) begin
        @hermitian X Y Z
        @operator H(t) :hermitian
    end
    spin = GradedMagnusSpin
    (; X, Y, Z, H) = spin
    x = ComplexF64[0 1; 1 0]
    y = ComplexF64[0 -im; im 0]
    z = ComplexF64[1 0; 0 -1]
    operators = Dict(X => x, Y => y, Z => z)
    a, b = 0.31, 1.03
    elapsed = t - a
    drive = Z + (1 // 3 + elapsed^2 / 2) * X + (elapsed + elapsed^3 / 4) * Y
    pulse = propagator(drive, (a, b); time=t)
    @test_throws ArgumentError magnus(pulse; algorithm=:unknown)
    @test_throws ArgumentError magnus(propagator(H(t), (a, b); time=t); algorithm=:recurrence)
    @test_throws r"exceeds max_terms" magnus(pulse; order=33, max_terms=10, algorithm=:recurrence)
    @test_throws r"exceeds max_terms" magnus(pulse; order=33, algorithm=:recurrence)
    @test_throws ArgumentError magnus(pulse * pulse; order=4, algorithm=:recurrence)
    @test magnus(propagator(drive, (a, a); time=t); order=4, algorithm=:recurrence) ==
        operator(identitymap(spin.space))

    @algebra GradedMagnusCommuting HilbertSpace(:graded_magnus_commuting; dimension=2) begin
        @hermitian P Q
        @commutators begin
            [P, Q] => 0
        end
    end
    (; P, Q) = GradedMagnusCommuting
    commuting = propagator(Q + sin(t) * P, (a, final_time); time=t)
    @test magnus(commuting; order=4, generator=true) ==
        magnus(commuting; order=1, generator=true, algorithm=:recurrence)
    @test free_indices(magnus(commuting; order=4)) == Set((final_time,))
    separate = propagator(X + sin(t) * P, (a, b); time=t)
    @test magnus(separate; order=4, generator=true) ==
        magnus(separate; order=1, generator=true, algorithm=:recurrence)
    @test domain(magnus(separate; order=4)) == Set((spin.space, GradedMagnusCommuting.space))

    if Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryTsit5Ext) !== nothing
        options = (; abstol=1e-13, reltol=1e-12)
        monomials = -im .* [z + x / 3, y, x / 2, y / 4]
        reference = polynomial_dyson_log(monomials, b - a, 4)
        previous = zeros(ComplexF64, 2, 2)
        for order in 1:4
            expression = magnus(pulse; order, generator=true, algorithm=:recurrence)
            @test isempty(free_indices(expression))
            actual = compile(expression, spin, operators; integrator=options)()
            @test isapprox(actual - previous, reference[order]; atol=1e-9)
            if order <= 3
                ordered = magnus(pulse; order, generator=true, algorithm=:ordered)
                @test isapprox(compile(ordered, spin, operators; integrator=options)(), actual; atol=1e-9)
            end
            previous = actual
        end
        gate = compile(magnus(pulse; order=4), spin, operators; integrator=options, storage=:dense)
        @test isapprox(gate(), exp(sum(reference)); atol=1e-9)
        @test gate()' * gate() ≈ Matrix{ComplexF64}(I, 2, 2)

        reverse_gate = compile(magnus(pulse'; order=4), spin, operators; integrator=options)
        @test isapprox(reverse_gate(), gate()'; atol=1e-9)

        projected_xy = ComplexF64[0 2; 0 0]
        projected_yx = projected_xy'
        bindings = merge(operators, Dict(X * Y => projected_xy, Y * X => projected_yx))
        linear = propagator(X + elapsed * Y, (a, b); time=t)
        generator = magnus(linear; order=2, generator=true, algorithm=:recurrence)
        duration = b - a
        expected = -im * (duration * x + duration^2 / 2 * y) +
                   duration^3 / 12 * (projected_xy - projected_yx)
        @test isapprox(compile(generator, spin, bindings; integrator=options)(), expected; atol=1e-9)
    end
end
