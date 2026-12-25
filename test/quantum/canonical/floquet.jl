using Test
using LinearAlgebra: I, norm
using Symbolics: @variables
using SymbolicQuantumTheory

@testset "Stroboscopic Floquet–Magnus evolution" begin
    @variables t g quadrature start stop unknown_frequency
    @algebra FloquetSpin HilbertSpace(:floquet_spin; dimension=2) begin
        @operator X :hermitian
        @operator Y :hermitian
        @operator Z :hermitian
        @commutators begin
            [X, Y] => 2im * Z
            [Y, Z] => 2im * X
            [Z, X] => 2im * Y
        end
    end
    x = ComplexF64[0 1; 1 0]
    y = ComplexF64[0 -im; im 0]
    z = ComplexF64[1 0; 0 -1]
    operators = Dict(FloquetSpin.X => x, FloquetSpin.Y => y, FloquetSpin.Z => z)
    matrix(expression) = compile(expression, FloquetSpin, operators)()
    unit = Matrix{ComplexF64}(I, 2, 2)
    T, r, hbar = 2π, 0.37, 1.3

    @testset "Commuting drive and endpoint phases" begin
        H = (0.19 + 0.32cos(t + 0.41) + 0.12sin(2t - 0.22)) * FloquetSpin.Z
        F = floquet_magnus(H; time=t, period=T, origin=r, order=2, hbar)
        @test F.origin == r
        @test F.period == T
        @test F.order == 2
        @test F.hbar == hbar
        @test matrix(F.hamiltonian) ≈ 0.19z atol=1e-12

        primitive(time) = 0.19time + 0.32sin(time + 0.41) - 0.06cos(2time - 0.22)
        exact_gate(a, b) = exp((-im * (primitive(b) - primitive(a)) / hbar) * z)
        a, b = r - 0.53, r + 2T + 0.68
        partial = r + 0.91
        expected_P = exact_gate(r, partial) * exp((im * (partial - r) * 0.19 / hbar) * z)
        @test matrix(F.micromotion(partial)) ≈ expected_P atol=1e-11
        @test matrix(F.micromotion(partial + 2T)) ≈ expected_P atol=1e-11
        for n in (-2, 0, 1, 3)
            @test matrix(F.micromotion(r + n*T)) ≈ unit atol=1e-11
        end
        @test matrix(propagator(F, (a, b))) ≈ exact_gate(a, b) atol=1e-10
        @test matrix(propagator(F, (b, a))) ≈ exact_gate(a, b)' atol=1e-10

        symbolic_P = F.micromotion(stop)
        @test symbolic_P isa QExpr
        @test matrix(substitute(symbolic_P, stop => partial)) ≈ expected_P atol=1e-11
        symbolic_gate = propagator(F, (start, stop))
        @test symbolic_gate isa QExpr
        bound = substitute(symbolic_gate, Dict(start => a, stop => b))
        @test matrix(bound) ≈ exact_gate(a, b) atol=1e-10
    end

    @testset "Circular drive through fourth degree" begin
        phase, coupling = 0.42, 0.043
        θ(time) = time + phase
        circular(amplitude) = amplitude * (cos(θ(t)) * FloquetSpin.X + sin(θ(t)) * FloquetSpin.Y)
        rotation(time) = exp((-im * θ(time) / 2) * z)
        Δ = hbar / 2
        function exact_gate(a, b, amplitude, in_quadrature=0)
            K = amplitude * x + in_quadrature * y - Δ * z
            return rotation(b) * exp((-im * (b - a) / hbar) * K) * rotation(a)'
        end
        a, b = r - 0.41, r + 3T + 0.39
        reference = exact_gate(a, b, coupling)

        # Over a full cycle the rotating-frame spinor contributes -I.
        # The nearby logarithm gives H_F = (1 - Δ / hypot(Δ, g)) R K R†.
        # Expanding that exact expression in g supplies each Magnus degree.
        x_r = rotation(r) * x * rotation(r)'
        second = -(coupling^2 / (2Δ)) * z
        third = (coupling^3 / (2Δ^2)) * x_r
        fourth = (3coupling^4 / (8Δ^3)) * z
        expected = (zeros(ComplexF64, 2, 2), second, second + third, second + third + fourth)
        models = map(1:4) do order
            floquet_magnus(circular(coupling); time=t, period=T, origin=r, order, hbar)
        end
        gates = map(models, expected) do F, hamiltonian
            @test matrix(F.hamiltonian) ≈ hamiltonian atol=1e-9
            gate = matrix(propagator(F, (a, b)))
            @test gate' * gate ≈ unit atol=1e-10
            return gate
        end
        errors = [norm(gate - reference) for gate in gates]
        @test errors[1] > errors[2] > errors[3] > errors[4]
        @test errors[4] < 5e-5

        F = last(models)
        cycle_error(n) = norm(matrix(propagator(F, (r, r + n*T))) -
                              exact_gate(r, r + n*T, coupling))
        @test 0 < cycle_error(1) < cycle_error(4) < 5e-5

        iq_drive = circular(g) + quadrature * (cos(θ(t)) * FloquetSpin.Y - sin(θ(t)) * FloquetSpin.X)
        symbolic = floquet_magnus(iq_drive; time=t, period=T, origin=r, order=2, hbar)
        plan = compile(propagator(symbolic, (start, stop)), FloquetSpin, operators;
                       free_parameters=(start, stop, g, quadrature))
        @test plan(a, b, coupling, 0.0) ≈ gates[2] atol=1e-10
        @test norm(plan(a + 0.19, b - 0.27, 0.031, -0.019) -
                   exact_gate(a + 0.19, b - 0.27, 0.031, -0.019)) < 2e-3
        @test plan(a, b, 0.0, 0.0) ≈ unit atol=1e-11
    end

    @testset "Static limits and symbolic carrier" begin
        static = floquet_magnus(0.13 * FloquetSpin.Z; time=t, period=T, origin=r, order=4, hbar)
        @test matrix(static.hamiltonian) ≈ 0.13z
        @test matrix(static.micromotion(r + 0.52)) == unit
        @test matrix(propagator(static, (-0.3, 1.4))) ≈ exp((-im * 1.7 * 0.13 / hbar) * z)
        zero_model = floquet_magnus(0 * FloquetSpin.Z; time=t, period=T, origin=r, order=2)
        @test matrix(zero_model.hamiltonian) == zeros(2, 2)
        @test matrix(propagator(zero_model, (r - 1, r + 2T))) == unit

        facts = Relations(positive=(unknown_frequency,))
        H = 0.25cos(unknown_frequency*t) * FloquetSpin.Z
        F = floquet_magnus(H; time=t, period=2π/unknown_frequency, order=1, relations=facts)
        @test matrix(F.hamiltonian) ≈ zeros(2, 2) atol=1e-12
        a, b, ω = 0.19, 1.23, 2.0
        bound = substitute(propagator(F, (a, b)), unknown_frequency => ω)
        @test matrix(bound) ≈ exp((-im * 0.25 * (sin(ω*b) - sin(ω*a)) / ω) * z) atol=1e-10
    end

    @testset "Input validation" begin
        H = cos(t) * FloquetSpin.X
        for invalid_period in (0, -1, Inf, unknown_frequency)
            @test_throws ArgumentError floquet_magnus(H; time=t, period=invalid_period)
        end
        @test_throws ArgumentError floquet_magnus(H; time=t, period=T, order=0)
        @test_throws ArgumentError floquet_magnus(H; time=t, period=T, order=5)
        @test_throws DomainError floquet_magnus(H; time=t, period=T, hbar=0)
        @test_throws ArgumentError floquet_magnus(H; time=t, period=T, order=1.5)
        @test_throws ArgumentError floquet_magnus(H; time=t, period=T, max_terms=0)
        @test_throws ArgumentError floquet_magnus(H; time=t + 1, period=T)
        @test_throws ArgumentError floquet_magnus(H; time=t, period=T, origin=Inf)
        @test_throws ArgumentError floquet_magnus(im * H; time=t, period=T)
        @test_throws ArgumentError floquet_magnus(exp(-t^2) * H; time=t, period=T)
        @test_throws ArgumentError floquet_magnus(cos((1 + 1e-9)*t) * FloquetSpin.X; time=t, period=T)
        @test_throws ArgumentError floquet_magnus(cos(unknown_frequency*t) * FloquetSpin.X; time=t, period=T)
    end
end
