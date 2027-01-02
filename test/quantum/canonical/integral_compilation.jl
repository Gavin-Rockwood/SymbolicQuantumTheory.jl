using Test
using SymbolicQuantumTheory
using LinearAlgebra: Diagonal, I, diagm, kron
using SparseArrays: issparse, sparse
using Symbolics: @variables

@testset "Compiling ordered scalar integrals" begin
    @variables t s A width phase frequency duration
    @algebra IntegratedPulseQubit HilbertSpace(:integrated_pulse_qubit; dimension=2) begin
        @hermitian X Z
    end
    q = IntegratedPulseQubit
    (; X, Z) = q
    x = [0.0 1.0; 1.0 0.0]
    z = [0.4 0.0; 0.0 -0.4]
    operators = Dict(X => x, Z => z)
    options = (; abstol=1e-13, reltol=1e-12)
    held = integral(sin(t) * A * X, t, (0, 1))
    zero_width = integral(sin(t) * A * X, t, (1, 1))
    @test_throws ArgumentError compile(held, q, operators)
    @test_throws ArgumentError compile(held, q, operators; integrator=(; maxstates=0))
    @test_throws ArgumentError compile(held, q, operators; integrator=options, max_dims=1)
    @test_throws ArgumentError compile(integral(guarded_divide(t, A), t, (1, 1)) * X,
        q, operators; integrator=options)
    zero_plan = compile(zero_width, q, operators; integrator=options)
    @test isequal(zero_plan.keys, (A,))
    @test zero_plan(2) == zeros(2, 2)
    @test isempty(compiled_terms(zero_plan).terms)
    variable_width = integral(A * sin(t) * X, t, (0, duration))
    @test iszero(to_numeric(variable_width, operators, Dict(A => 2, duration => 0); integrator=options))

    if Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryTsit5Ext) === nothing
        error = try
            compile(held, q, operators; integrator=options)
        catch exception
            exception
        end
        @test error isa ArgumentError && occursin("import SciMLBase, OrdinaryDiffEqTsit5", sprint(showerror, error))
    else
        a, b = 0.37, 2.83
        m = (a + b) / 2
        σ, ω, φ = (b - a) / 4, 2π * 5.13, 0.42
        waveform(t, σ, ω, φ, center) = (exp(-((t - center) / σ)^2 / 2) - exp(-2)) * cos(ω * t + φ)
        function moments(b, σ, ω, φ)
            center = (a + b) / 2
            h = (b - a) / 4096
            grid = range(a, b; length=4097)
            f = map(t -> waveform(t, σ, ω, φ, center), grid)
            weights = [index in (1, 4097) ? 1 : iseven(index) ? 4 : 2 for index in eachindex(grid)]
            return h / 3 * sum(weights .* f), h / 3 * sum(weights .* (grid .- center) .* f)
        end
        function reference(amplitude, b, σ, ω, φ)
            m0, m1 = moments(b, σ, ω, φ)
            return -im * (b - a) * z - im * amplitude * m0 * x + amplitude * m1 * (z * x - x * z)
        end

        drive = Z + A * waveform(t, σ, ω, φ, m) * X
        generator = evaluate_integrals(magnus(propagator(drive, (a, b); time=t);
                                             order=2, generator=true))
        plan = compile(generator, q, operators; integrator=options)
        gate = compile(exp(generator), q, operators; integrator=options, storage=:dense)
        @test isequal(plan.keys, (A,))
        # No runtime interval reaches the solver during the amplitude sweep.
        @test isempty(plan.integrals) && isempty(gate.integrals)
        terms = compiled_terms(plan)
        @test !isempty(terms.terms)
        for amplitude in (0.0, 0.13, 0.73, -0.39)
            expected = reference(amplitude, b, σ, ω, φ)
            @test isapprox(plan(amplitude), expected; atol=1e-9)
            @test isapprox(gate(Dict(A => amplitude)), exp(expected); atol=1e-9)
            assembled = terms.constant + sum(matrix * coefficient(Dict(A => amplitude), 0)
                                              for (matrix, coefficient) in terms.terms)
            @test assembled ≈ plan(amplitude)
        end

        # The local t is also the name of a free endpoint in this expression.
        scaled_word = (1 + 2im) * integral(sin(t) * integral(s, s, (0, t)), t, (0, t)) * X * Z
        product = [1.0 3.0; 2.0 4.0]
        sparse_plan = compile(scaled_word, q, Dict(X * Z => sparse(product));
                              integrator=options, storage=:sparse, scalar=2, energy_shift=0.5)
        @test_throws ArgumentError compile(exp(scaled_word), q, Dict(X * Z => sparse(product));
                                           integrator=options, storage=:sparse)
        @test isequal(sparse_plan.keys, (t,))
        @test length(only(sparse_plan.integrals.intervals).group.states) == 2
        @test_throws ArgumentError compiled_terms(sparse_plan)
        destination = sparse(zeros(ComplexF64, 2, 2))
        for endpoint in (1.3, -0.8, 0.0)
            coefficient = (1 + 2im) * (-endpoint^2 * cos(endpoint) / 2 + endpoint * sin(endpoint) +
                                        cos(endpoint) - 1)
            expected = 2 * (coefficient * product - 0.5I)
            @test issparse(sparse_plan(endpoint))
            @test sparse_plan(endpoint) ≈ expected
            @test evaluate!(destination, sparse_plan, Dict(t => _ -> endpoint), 9.0) === destination
            @test destination ≈ expected
        end

        fixed = integral(sin(t), t, (0, b))
        live = integral(cos(frequency * t) * integral(sin(s), s, (0, t)), t, (0, b))
        shared_gate = compile(exp(fixed * X + live * Z) * exp(live * X), q, operators;
                              integrator=options, storage=:dense)
        shared = only(shared_gate.integrals.intervals).group
        @test length(shared.states) == 2
        @test length(shared.terminals) == 1
        nested = sin(b) - b / 2 - sin(2b) / 4
        @test shared_gate(1) ≈ exp((1 - cos(b)) * x + nested * z) * exp(nested * x)

        L = 0.74
        polynomial = dyson(propagator(X + (t - a) * Z, (a, a + L); time=t); order=2)
        series = compile(polynomial, q, operators; integrator=options)
        dyson_reference = I - im * (L * x + L^2 / 2 * z) - L^2 / 2 * x^2 -
                          L^3 / 6 * x * z - L^3 / 3 * z * x - L^4 / 8 * z^2
        @test isapprox(series(), dyson_reference; atol=1e-9)

        dynamic_drive = Z + A * waveform(t, width, frequency, phase, (a + duration) / 2) * X
        dynamic_generator = evaluate_integrals(magnus(propagator(dynamic_drive, (a, duration); time=t);
                                                     order=2, generator=true))
        dynamic_gate = compile(exp(dynamic_generator), q, operators;
            free_parameters=(A, duration, width, frequency, phase), integrator=options, storage=:dense)
        @test length(dynamic_gate.integrals.intervals) == 1
        samples = [(0.31, b, σ, ω, φ), (0.31, b - 0.2, σ, ω, φ),
                   (0.31, b, σ / 2, ω, φ), (0.31, b, σ, ω - 4, φ), (0.31, b, σ, ω, φ + 0.35)]
        tasks = map(samples) do values
            Threads.@spawn dynamic_gate(values...)
        end
        for (values, task) in zip(samples, tasks)
            expected = exp(reference(values...))
            @test isapprox(fetch(task), expected; atol=1e-9)
            dest = zeros(ComplexF64, 2, 2)
            @test evaluate!(dest, dynamic_gate, values...) === dest
            @test isapprox(dest, expected; atol=1e-9)
        end
        calibrated = compile(dynamic_generator, q, operators;
            parameters=Dict(duration => b, width => σ, frequency => ω, phase => φ),
            free_parameters=(A,), integrator=options)
        @test isempty(calibrated.integrals)
        @test isapprox(calibrated(0.31), reference(first(samples)...); atol=1e-9)

        @algebra IntegratedPulseOscillator HilbertSpace(:integrated_pulse_oscillator; dimension=6) begin
            @hermitian D B
        end
        oscillator = IntegratedPulseOscillator
        (; D, B) = oscillator
        drift = 0.4 * Diagonal(0:5)
        ladder = diagm(1 => sqrt.(1:5))
        displacement = ladder + ladder'
        drive6 = D + A * waveform(t, width, frequency, phase, (a + duration) / 2) * B
        omega6 = evaluate_integrals(magnus(propagator(drive6, (a, duration); time=t);
                                          order=2, generator=true))
        gate6 = compile(exp(omega6), oscillator, Dict(D => drift, B => displacement);
            free_parameters=(A, duration, width, frequency, phase), integrator=options)
        group2 = only(dynamic_gate.integrals.intervals).group
        group6 = only(gate6.integrals.intervals).group
        @test length(group2.states) == length(group6.states)
        @test length(group2.kernels) == length(group6.kernels)
        @test length(group2.terminals) == length(group6.terminals)
        amplitude, endpoint, σ6, ω6, φ6 = last(samples)
        m0, m1 = moments(endpoint, σ6, ω6, φ6)
        expected6 = -im * (endpoint - a) * drift - im * amplitude * m0 * displacement +
                    amplitude * m1 * (drift * displacement - displacement * drift)
        @test isapprox(gate6(last(samples)...), exp(expected6); atol=1e-9)

        qt_extension = Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryQuantumToolboxExt)
        if qt_extension !== nothing
            qt = qt_extension.QT
            neighbor = IntegratedPulseQubit(:integrated_pulse_neighbor)
            bindings = Dict(X => qt.QuantumObject(x), neighbor.Z => z)
            joint = compile(integral(cos(t), t, (0, duration)) * X * neighbor.Z,
                            (q, neighbor), bindings; integrator=options)
            value = joint(0.73)
            @test value.dimensions == qt.Dimensions((2, 2))
            @test value.data ≈ sin(0.73) * kron(x, z)
            dest = qt.QuantumObject(zeros(4, 4); dims=(2, 2))
            @test evaluate!(dest, joint, 0.73) === dest
            @test dest.data ≈ value.data
        end
    end
end

if Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryTsit5Ext) !== nothing
    @testset "Prepared operators refresh held scalar integral inputs" begin
        @variables g t
        q = HilbertSpace(:prepared_integral_operator; dimension=2)
        X = operator(:X, q)
        matrix = Float64[0 1; 1 0]
        H = integral(sin(g*t), t, (0, 1)) * X
        evaluate = prepare_numeric(H, Dict(X => matrix), Dict(g => 1.0); integrator=(;))
        initial = evaluate()
        @test initial ≈ (1 - cos(1.0)) * matrix
        @test evaluate(Dict(g => 1.5)) ≈ ((1 - cos(1.5)) / 1.5) * matrix
        @test evaluate() ≈ initial
    end
end
