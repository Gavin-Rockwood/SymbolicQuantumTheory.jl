using Test
using LinearAlgebra: I, norm
using Symbolics: @variables
using SymbolicQuantumTheory

@testset "Schrieffer–Wolff endpoint dressing and propagation" begin
    @algebra EvolutionSWSpin HilbertSpace(:sw_evolution_spin; dimension=2) begin
        @operator Z :hermitian
        @operator D U
        @adjoints D => U
        @commutators begin
            [Z, D] => 2D
            [Z, U] => -2U
            [D, U] => Z
        end
    end
    @variables t g a b
    q = EvolutionSWSpin
    x = ComplexF64[0 1; 1 0]
    y = ComplexF64[0 -im; im 0]
    z = ComplexF64[1 0; 0 -1]
    up = ComplexF64[0 1; 0 0]
    operators = Dict(q.Z => z, q.D => up, q.U => up')
    matrix(expr, strength) = compile(substitute(expr, g => strength), q, operators)()
    unit = Matrix{ComplexF64}(I, 2, 2)
    lo, hi, strength = 0.37, 2.51, 0.08
    hbar = 1 // 2

    function exact_circular(left, right, amplitude, ν, ℏ)
        rotation(time) = exp((-im * ν * time / 2) * z)
        H_rot = (1 - ℏ*ν/2) * z + amplitude * x
        return rotation(right) * exp((-im * (right-left) / ℏ) * H_rot) * rotation(left)'
    end

    @testset "Static limit and signed intervals" begin
        V = q.D + q.U
        static = schrieffer_wolff(q.Z, V; parameter=g, order=2)
        harmonic_static = schrieffer_wolff(q.Z, V; time=t, parameter=g, order=2)
        W = exp((-im * strength / 2) * y)
        G = (-im * (hi - lo) * (1 + strength^2 / 2)) * z
        @test matrix(dressing(static, lo), strength) ≈ W atol=1e-11
        @test matrix(dressing(static, hi), strength) ≈ W atol=1e-11
        @test matrix(dressing(harmonic_static, hi), strength) ≈ W atol=1e-11
        gate = matrix(propagator(static, (lo, hi)), strength)
        @test gate ≈ W * exp(G) * W' atol=1e-11
        @test matrix(propagator(harmonic_static, (lo, hi)), strength) ≈ gate atol=1e-11
        @test matrix(propagator(static, (hi, lo)), strength) ≈ gate' atol=1e-11
        @test matrix(propagator(static, (lo, lo)), strength) ≈ unit atol=1e-11
        @test matrix(magnus(static, (lo, lo); generator=true), strength) ≈ zeros(2, 2)
        @test matrix(dyson(static, (lo, lo)), strength) ≈ unit
    end

    @testset "Detuned circular drive and connection" begin
        ν = 3
        transition = exp(-im*ν*t) * q.D
        V = transition + transition'
        Δ = 2 - hbar*ν
        models = [schrieffer_wolff(q.Z, V; time=t, parameter=g, hbar, order) for order in 1:4]
        reference = exact_circular(lo, hi, strength, ν, hbar)
        gates = [matrix(propagator(sw, (lo, hi)), strength) for sw in models]
        errors = [norm(gate - reference) for gate in gates]
        @test errors[1] > errors[2] > errors[3] > errors[4]
        @test errors[4] < 1e-3

        sw = models[2]
        Xθ(time) = cos(ν*time) * x + sin(ν*time) * y
        Yθ(time) = cos(ν*time) * y - sin(ν*time) * x
        W(time, amp) = cos(amp/Δ) * unit - im * sin(amp/Δ) * Yθ(time)
        Wdot(time, amp) = im * ν * sin(amp/Δ) * Xθ(time)
        @test matrix(dressing(sw, lo), strength) ≈ W(lo, strength) atol=1e-11
        @test matrix(dressing(sw, hi), strength) ≈ W(hi, strength) atol=1e-11
        @test norm(Yθ(lo) * Yθ(hi) - Yθ(hi) * Yθ(lo)) > 0.1

        # Differentiate the elementary 2×2 dressing independently. The
        # even part isolates the retained second-degree connection term.
        function moving(time, amp)
            U = W(time, amp)
            return U' * (z + amp * Xθ(time)) * U - im * hbar * U' * Wdot(time, amp)
        end
        small = 0.0125
        even = (moving(lo, small) + moving(lo, -small)) / 2
        @test even ≈ matrix(sw.effective_hamiltonian, small) atol=5e-7
        @test norm(moving(lo, small) - W(lo, small)'*(z + small*Xθ(lo))*W(lo, small)) > 0.04

        G = (-im * (hi-lo) * (1 + strength^2/Δ) / hbar) * z
        @test gates[2] ≈ W(hi, strength) * exp(G) * W(lo, strength)' atol=1e-10
        @test matrix(magnus(sw, (lo, hi); order=2), strength) ≈ gates[2] atol=1e-10
        @test matrix(magnus(sw, (lo, hi); order=2, generator=true), strength) ≈ G atol=1e-10
        @test matrix(dyson(sw, (lo, hi); order=2), strength) ≈
              W(hi, strength) * (unit + G + G^2/2) * W(lo, strength)' atol=1e-10

        plan = compile(propagator(last(models), (a, b)), q, operators; free_parameters=(a, b, g))
        @test plan(lo, hi, strength) ≈ gates[4] atol=1e-10
        @test plan(hi, lo, strength) ≈ gates[4]' atol=1e-10
        @test plan(lo, lo, strength) ≈ unit atol=1e-10
        @test norm(plan(lo + 0.21, hi - 0.17, 0.06) -
                   exact_circular(lo + 0.21, hi - 0.17, 0.06, ν, hbar)) < 1e-3

        @test_throws ArgumentError dressing(sw, Inf)
        @test_throws ArgumentError propagator(sw, (lo, 1 + im))
        @test_throws ArgumentError magnus(sw, (lo, hi); order=-1)
    end

    @testset "Resonant retained drive" begin
        ν = 4
        transition = exp(-im*ν*t) * q.D
        sw = schrieffer_wolff(q.Z, transition + transition'; time=t, parameter=g, hbar)
        left, right, amplitude = 0.27, 0.49, 0.05
        @test matrix(dressing(sw, left), amplitude) ≈ unit atol=1e-12
        @test_throws ArgumentError matrix(propagator(sw, (left, right)), amplitude)

        first = evaluate_integrals(magnus(sw, (left, right); order=1))
        second = evaluate_integrals(magnus(sw, (left, right); order=2))
        reference = exact_circular(left, right, amplitude, ν, hbar)
        first_gate, second_gate = map(expr -> matrix(expr, amplitude), (first, second))
        @test norm(second_gate - reference) < norm(first_gate - reference)
        @test norm(second_gate - reference) < 0.01
        @test second_gate' * second_gate ≈ unit atol=1e-10

        if Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryTsit5Ext) !== nothing
            held = magnus(sw, (a, b); order=2)
            plan = compile(held, q, operators; free_parameters=(a, b, g), integrator=(;))
            @test plan(left, right, amplitude) ≈ second_gate atol=1e-9
        end
    end

    @testset "Counter-rotating dressing with a retained harmonic" begin
        drive = cos(2t) * (q.D + q.U)
        sw = schrieffer_wolff(q.Z, drive; time=t, parameter=g, order=2)
        left, right, amplitude = -0.085, 0.105, 0.057
        @test norm(matrix(dressing(sw, left), amplitude) - unit) > 1e-3
        @test norm(matrix(dressing(sw, right), amplitude) - unit) > 1e-3

        expression = evaluate_integrals(magnus(sw, (left, right); order=2))
        gate = matrix(expression, amplitude)
        steps = 128
        dt = (right - left) / steps
        reference = foldl(0:steps-1; init=unit) do accumulated, j
            midpoint = left + (j + 0.5) * dt
            H = z + amplitude * cos(2midpoint) * x
            return exp((-im * dt) * H) * accumulated
        end
        @test norm(gate - reference) < 1e-6
    end
end
