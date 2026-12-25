using Test
using LinearAlgebra: I, norm, kron
using SymbolicQuantumTheory
using Symbolics: @variables
import Symbolics

@testset "Static-reference interaction picture" begin
    @algebra InteractionQubit HilbertSpace(:interaction_qubit; dimension=2) begin
        @operator N :hermitian
        @operator Z :hermitian
        @operator raise lower X
        @adjoints raise => lower
        @commutators begin
            [N, raise] => raise
            [N, lower] => -lower
            [raise, lower] => Z
            [Z, raise] => 2raise
            [Z, lower] => -2lower
            [Z, N] => 0
        end
    end
    @variables t
    q = InteractionQubit
    n = [0 0; 0 1]
    up, down = [0 0; 1 0], [0 1; 0 0]
    operators = Dict(q.N => n, q.raise => up, q.lower => down, q.Z => [-1 0; 0 1])
    a, b, r, hbar = 0.36, 1.47, -0.7, 3//2
    drift = 4 * q.N
    envelope(time) = exp(-((time - 0.42) / 0.31)^2)
    H = 5 * q.N + envelope(t) * (q.raise + q.lower)
    H_I = interaction_picture(H, drift; time=t, origin=r, hbar)
    sample = compile(H_I, q, operators)
    frame(time) = exp((-im * 4 * (time - r) / hbar) * n)
    for at in (a, 0.71, b)
        W = frame(at)
        @test sample(at) ≈ W' * (n + envelope(at) * (up + down)) * W
    end

    @test_throws ArgumentError interaction_picture(H, t * q.N; time=t)
    @test_throws ArgumentError interaction_picture(propagator(H, (a, b); time=t), t * q.N)
    typed_time = Symbolics.variable(:t; T=Float64)
    typed_H = 5 * q.N + envelope(typed_time) * (q.raise + q.lower)
    typed_pulse = propagator(typed_H, (a, b); time=typed_time)
    renamed_pulse = rename_index(typed_pulse, :t => :shifted_time)
    @test isequal(renamed_pulse, typed_pulse)
    @test hash(renamed_pulse) == hash(typed_pulse)
    for candidate in (typed_pulse, renamed_pulse)
        @test_throws ArgumentError interaction_picture(candidate, typed_time * q.N)
        external_drift = interaction_picture(candidate, t * q.N)
        @test free_indices(external_drift.pulse) == Set((t,))
    end
    start_parameter = interaction_picture(propagator(H, (t, b); time=t), drift)
    @test free_indices(start_parameter.pulse) == Set((t,))
    unperturbed = compile(magnus(start_parameter; order=0), q, operators)
    @test unperturbed(a) ≈ exp((-im * 4 * (b - a)) * n)
    @test_throws ArgumentError interaction_picture(H, q.raise; time=t)
    @test_throws ArgumentError interaction_picture(H, drift; time=t, origin=t)
    @test_throws r"unresolved energy gap" interaction_picture(H + q.X, drift; time=t)
    @test_throws DomainError interaction_picture(H, drift; time=t, hbar=0)

    equal = interaction_picture(propagator(drift, (a, b); time=t, hbar), drift; origin=r)
    bare = exp((-im * 4 * (b - a) / hbar) * n)
    @test compile(magnus(equal; order=0), q, operators)() ≈ bare
    @test compile(dyson(equal; order=2), q, operators)() ≈ bare
    @test compile(magnus(equal; generator=true), q, operators)() == zeros(2, 2)
    @test compile(equal.finish, q, operators)() ≈ frame(b)
    @test compile(equal.start_adjoint, q, operators)() ≈ frame(a)'
    backward = interaction_picture(propagator(drift, (b, a); time=t, hbar), drift)
    @test compile(magnus(backward; order=0), q, operators)() ≈ bare'
    @test compile(backward.start_adjoint, q, operators)() == Matrix{ComplexF64}(I, 2, 2)

    spectator = q(:interaction_spectator)
    joined = propagator(drift + 0 * spectator.N, (a, b); time=t, hbar)
    joined_picture = interaction_picture(joined, drift)
    joined_operators = merge(operators, Dict(spectator.N => n))
    @test compile(magnus(joined_picture; generator=true), (q, spectator), joined_operators)() ==
          zeros(4, 4)
    @test compile(magnus(joined_picture; order=0), (q, spectator), joined_operators)() ≈
          kron(bare, Matrix{Int}(I, 2, 2))

    if Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryTsit5Ext) !== nothing
        ω, amplitude = 3.0, 0.45
        phase(time) = cos(ω*time) - im*sin(ω*time)
        drive = amplitude * (phase(t) * q.raise + conj(phase(t)) * q.lower)
        pulse = propagator(5 * q.N + drive, (a, b); time=t, hbar)
        pictures = (interaction_picture(pulse, drift), interaction_picture(pulse, drift; origin=r))
        carrier(time) = exp((-im * ω * time) * n)
        reference = carrier(b) * exp((-im * (b - a) / hbar) *
                    ((5 - hbar * ω) * n + amplitude * (up + down))) * carrier(a)'
        numerical(expr) = compile(expr, q, operators; integrator=(;))()
        first_order = numerical(magnus(first(pictures); order=1))
        third_orders = map(pic -> numerical(magnus(pic; order=3, algorithm=:recurrence)), pictures)
        @test third_orders[1] ≈ third_orders[2] atol=1e-9
        @test norm(third_orders[1] - reference) < norm(first_order - reference)
        @test third_orders[1]' * third_orders[1] ≈ Matrix{ComplexF64}(I, 2, 2)
        reversed = propagator(5 * q.N + drive, (b, a); time=t, hbar)
        reversed_picture = interaction_picture(reversed, drift; origin=r)
        @test numerical(magnus(reversed_picture; order=3, algorithm=:recurrence)) ≈ third_orders[2]' atol=1e-9
        @test dyson(first(pictures); order=1) isa QExpr
    end
end
