using Test
using LinearAlgebra: I, norm
using Symbolics: @variables
using SymbolicQuantumTheory

@testset "Commutator-free steps" begin
    @variables t start stop amplitude ħ
    @algebra CommutatorFreeSpin HilbertSpace(:commutator_free_spin; dimension=2) begin
        @operator X :hermitian
        @operator Y :hermitian
        @operator Z :hermitian
    end
    q = CommutatorFreeSpin
    x = ComplexF64[0 1; 1 0]
    y = ComplexF64[0 -im; im 0]
    z = ComplexF64[1 0; 0 -1]
    operators = Dict(q.X => x, q.Y => y, q.Z => z)
    unit = Matrix{ComplexF64}(I, 2, 2)
    hbar, drift, ω, phase = 3//2, 0.23, 2.9, 0.41
    angle(time) = ω*time + phase
    H = drift*q.Z + amplitude * (cos(angle(t))*q.X + sin(angle(t))*q.Y)
    pulse = propagator(H, (start, stop); time=t, hbar)
    expressions = map(order -> commutator_free(pulse; order), (2, 4))

    @testset "Step structure and Gauss samples" begin
        midpoint, fourth = expressions
        @test midpoint.method === exp
        @test fourth.method === (*) && length(fourth.arguments) == 2
        @test all(factor -> factor.method === exp, fourth.arguments)
        @test isequal(commutator_free(pulse), fourth)

        left, right, g = 0.32, 0.73, 0.63
        h = right - left
        G(time) = (-im/hbar) * (drift*z + g * (cos(angle(time))*x + sin(angle(time))*y))
        t1, t2 = left + h*(1/2 - sqrt(3)/6), left + h*(1/2 + sqrt(3)/6)
        α, β = (3-2sqrt(3))/12, (3+2sqrt(3))/12
        expected = (exp(h*G(left + h/2)),
                    exp(h*(α*G(t1) + β*G(t2))) * exp(h*(β*G(t1) + α*G(t2))))
        for (expression, reference) in zip(expressions, expected)
            step = compile(expression, q, operators; free_parameters=(start, stop, amplitude))
            gate = step(left, right, g)
            @test gate ≈ reference atol=1e-12
            @test step(right, left, g) ≈ gate' atol=1e-12
            @test gate' * gate ≈ unit atol=1e-12
            @test step(left, right, 0.0) ≈ exp((-im*h*drift/hbar)*z) atol=1e-12
        end
    end

    @testset "Global step-size convergence" begin
        a, b, g = 0.29, 1.83, 0.63
        rotation(time) = exp((-im * angle(time) / 2) * z)
        rotating_H = (drift - hbar*ω/2) * z + g*x
        reference = rotation(b) * exp((-im * (b-a) / hbar) * rotating_H) * rotation(a)'
        for (expression, order) in zip(expressions, (2, 4))
            step = compile(expression, q, operators; free_parameters=(start, stop, amplitude))
            errors = map((4, 8, 16)) do n
                grid = range(a, b; length=n+1)
                gate = foldl(1:n; init=unit) do accumulated, j
                    step(grid[j], grid[j+1], g) * accumulated
                end
                return norm(gate - reference)
            end
            @test errors[1] > errors[2] > errors[3] > 0
            @test errors[1]/errors[2] ≈ 2^order rtol=0.1
            @test errors[2]/errors[3] ≈ 2^order rtol=0.1
        end
    end

    @testset "Static and zero-width intervals" begin
        a, b = 1//4, 5//4
        static = propagator(0.21*q.X + drift*q.Z, (a, b); time=t, hbar)
        exact = exp((-im * (b-a)/hbar) * (0.21x + drift*z))
        zero = propagator(H, (a, a); time=t, hbar)
        guarded_zero = propagator(H, (a, a); time=t, hbar=ħ)
        for order in (2, 4)
            @test compile(commutator_free(static; order), q, operators)() ≈ exact atol=1e-12
            identity = commutator_free(zero; order)
            @test domain(identity) == domain(zero)
            @test codomain(identity) == codomain(zero)
            @test compile(identity, q, operators)() == unit
            @test_throws ArgumentError commutator_free(guarded_zero; order)
        end
    end

    @testset "Validation and procedure replay" begin
        @test_throws ArgumentError commutator_free(q.X)
        @test_throws ArgumentError commutator_free(pulse * pulse)
        for invalid_order in (0, 1, 3, 5, 2.0, true)
            @test_throws ArgumentError commutator_free(pulse; order=invalid_order)
        end

        @procedure recipe begin
            @step propagator (start, stop) time=t hbar=hbar
            @step commutator_free order=4
        end
        buffer = IOBuffer()
        save_procedure(buffer, recipe)
        seekstart(buffer)
        replay = load_procedure(buffer; bindings=(; start, stop, t, hbar))
        restored, history = replay(H)
        @test restored isa QExpr && isequal(restored, last(expressions))
        @test map(step -> step.operation, history.steps) == [propagator, commutator_free]
    end
end
