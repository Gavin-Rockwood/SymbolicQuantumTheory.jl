using Test
using LinearAlgebra: I, norm
using Symbolics: @variables
using SymbolicQuantumTheory

if Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryTsit5Ext) !== nothing
    @testset "Finite-pulse order, tolerance, and partition convergence" begin
        @variables t start stop amplitude frequency phase
        @algebra ConvergenceSpin HilbertSpace(:convergence_spin; dimension=2) begin
            @hermitian X Y Z
        end
        (; X, Y, Z) = ConvergenceSpin
        x = ComplexF64[0 1; 1 0]
        y = ComplexF64[0 -im; im 0]
        z = ComplexF64[1 0; 0 -1]
        operators = Dict(X => x, Y => y, Z => z)
        drift = 0.17
        angle = frequency * t + phase
        drive = drift * Z + amplitude * (cos(angle) * X + sin(angle) * Y)
        pulse = propagator(drive, (start, stop); time=t)
        free_parameters = (start, stop, amplitude, frequency, phase)
        tight = (; abstol=1e-13, reltol=1e-12)

        # For R(t) = exp(-iθ(t) Z/2), the lab Hamiltonian in this analytic
        # problem becomes (drift - ω/2) Z + g X in the rotating coordinates.
        # Return to the lab frame at both actual endpoints.
        rotation(time, ω, φ) = exp(-im * (ω * time + φ) / 2 * z)
        function exact(a, b, g, ω, φ)
            rotating_H = (drift - ω / 2) * z + g * x
            return rotation(b, ω, φ) * exp(-im * (b - a) * rotating_H) * rotation(a, ω, φ)'
        end

        expressions = map(order -> magnus(pulse; order), 1:4)
        function gate_plan(expression, values, integrator=tight)
            parameters = Dict(zip(free_parameters, values))
            return compile(expression, ConvergenceSpin, operators; parameters, integrator, storage=:dense)
        end
        values = (0.37, 1.69, 0.65, 3.17, 0.42)
        a, b, g, ω, φ = values
        reference = exact(values...)
        fourth_order = compile(last(expressions), ConvergenceSpin, operators;
                               free_parameters, integrator=tight, storage=:dense)
        gates = (map(expression -> gate_plan(expression, values)(), expressions[1:3])...,
                 fourth_order(values...))
        errors = map(gate -> norm(gate - reference), gates)
        @test errors[1] > errors[2] > errors[3] > errors[4]
        @test errors[1] > 0.2
        @test errors[4] < 0.01
        @test all(gate -> norm(gate' * gate - I) < 1e-12, gates)

        # Keep the truncation and interval fixed when isolating solver error.
        loose = gate_plan(expressions[2], values, (; abstol=1e-3, reltol=1e-2))()
        refined = gate_plan(expressions[2], values, (; abstol=1e-7, reltol=1e-6))()
        loose_distance = norm(loose - gates[2])
        refined_distance = norm(refined - gates[2])
        @test refined_distance < loose_distance
        @test refined_distance < 1e-5

        # Keep the order and solver tolerances fixed when subdividing the pulse.
        # Every subinterval still evaluates the original absolute carrier phase.
        partition_plan = compile(expressions[2], ConvergenceSpin, operators;
            free_parameters=(start, stop), parameters=Dict(amplitude => g, frequency => ω, phase => φ),
            integrator=tight, storage=:dense)
        function partitioned(steps)
            bounds = range(a, b; length=steps + 1)
            return foldl(1:steps; init=Matrix{ComplexF64}(I, 2, 2)) do accumulated, j
                return partition_plan(bounds[j], bounds[j + 1]) * accumulated
            end
        end
        half_steps = norm(partitioned(2) - reference)
        quarter_steps = norm(partitioned(4) - reference)
        @test errors[2] > half_steps > quarter_steps
        @test quarter_steps < errors[2] / 20

        backward = fourth_order(b, a, g, ω, φ)
        @test norm(backward * last(gates) - I) < 1e-9
        @test norm(backward - reference') ≈ errors[4] atol=1e-9

        truncated_dyson = gate_plan(dyson(pulse; order=2), values)()
        defect = norm(truncated_dyson' * truncated_dyson - I)
        @test defect > 1e-3
        @test norm(truncated_dyson - reference) > errors[4]

        for sample in ((-0.23, 0.91, 0.48, 2.58, -0.56), (0.38, 1.33, 0.7, 3.95, 0.71))
            @test norm(fourth_order(sample...) - exact(sample...)) < 0.01
        end

        # A larger single interval can give a poor fourth-order gate even
        # though the exponential itself stays unitary.
        strong = (0.37, 5.17, 0.95, 3.17, 0.42)
        unrefined = fourth_order(strong...)
        @test norm(unrefined - exact(strong...)) > 0.1
        @test norm(unrefined' * unrefined - I) < 1e-12
    end
end
