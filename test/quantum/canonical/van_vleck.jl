using Test
using LinearAlgebra: Hermitian, I, eigvals, norm
using Symbolics: @variables
using SymbolicQuantumTheory

@testset "van Vleck Hamiltonian and periodic kick" begin
    @variables t a b amplitude quadrature
    @algebra VanVleckSpin HilbertSpace(:van_vleck_spin; dimension=2) begin
        @operator X :hermitian
        @operator Y :hermitian
        @operator Z :hermitian
        @commutators begin
            [X, Y] => 2im * Z
            [Y, Z] => 2im * X
            [Z, X] => 2im * Y
        end
    end
    q = VanVleckSpin
    x = ComplexF64[0 1; 1 0]
    y = ComplexF64[0 -im; im 0]
    z = ComplexF64[1 0; 0 -1]
    operators = Dict(q.X => x, q.Y => y, q.Z => z)
    matrix(expression) = compile(expression, q, operators)()
    unit = Matrix{ComplexF64}(I, 2, 2)

    hbar, ω, phase = 1.2, 4.2, 0.31
    T = 2π / ω
    g, drift = 0.23, 0.17
    inverse = inv(hbar * ω)
    θ(time) = ω * time + phase
    H = drift * q.Z + g * (cos(θ(t)) * q.X + sin(θ(t)) * q.Y)
    models = map(order -> van_vleck(H; time=t, period=T, order, hbar), 0:2)
    heff = map(V -> matrix(V.hamiltonian), models)

    @testset "Expansion and derivative connection by degree" begin
        @test [V.order for V in models] == [0, 1, 2]
        @test last(models).period == T
        @test last(models).hbar == hbar
        @test heff[1] ≈ drift * z atol=1e-11
        @test heff[2] ≈ (drift - g^2 * inverse) * z atol=1e-11
        @test heff[3] ≈ (drift - g^2 * inverse - 2drift*g^2 * inverse^2) * z atol=1e-11

        kick_plans = map(models) do V
            compile(V.kick(t), q, operators; free_parameters=(t,))
        end
        kick_at(angle) = map(plan -> plan((angle - phase) / ω), kick_plans)
        function kick_degrees(angle)
            k0, k1, k2 = kick_at(angle)
            return k0 / inverse, (k1 - k0) / inverse^2, (k2 - k1) / inverse^3
        end
        bracket(A, B) = A * B - B * A
        h0, h1, h2 = heff[1], (heff[2] - heff[1]) / inverse, (heff[3] - heff[2]) / inverse^2

        for angle in (0.21, 1.68, 4.37)
            K1, K2, K3 = kick_degrees(angle)
            Yθ = cos(angle) * y - sin(angle) * x
            @test K1 ≈ -g * Yθ atol=1e-10
            @test K2 ≈ (-2drift*g) * Yθ atol=1e-10
            @test K3 ≈ (4g^3/3 - 4drift^2*g) * Yθ atol=1e-9
            @test norm(K3 - K3') < 1e-10

            # Treat the fitted kick coefficients as a power series in
            # 1/(hbar*ω) and differentiate them in carrier angle.
            step = 1e-5
            derivative = map((hi, lo) -> (hi - lo) / (2step),
                             kick_degrees(angle + step), kick_degrees(angle - step))
            D1, D2, D3 = derivative
            lab = drift * z + g * (cos(angle) * x + sin(angle) * y)
            r0 = lab - D1
            r1 = im * bracket(K1, lab) - D2 - (im/2) * bracket(K1, D1)
            r2 = im * bracket(K2, lab) - bracket(K1, bracket(K1, lab)) / 2 - D3 -
                 (im/2) * (bracket(K1, D2) + bracket(K2, D1)) +
                 bracket(K1, bracket(K1, D1)) / 6
            @test r0 ≈ h0 atol=1e-7
            @test r1 ≈ h1 atol=1e-7
            @test r2 ≈ h2 atol=1e-7
        end
        for plan in kick_plans
            mean_kick = sum(plan((2π*j/12 - phase) / ω) for j in 0:11) / 12
            @test norm(mean_kick) < 1e-10
        end
    end

    @testset "Quasienergies and signed gates" begin
        rotation(time, δ=0.0) = exp((-im * (θ(time) + δ) / 2) * z)
        function exact_gate(lo, hi, strength=g, in_quadrature=0.0; shift=0.0)
            K = strength * x + in_quadrature * y + (drift - hbar*ω/2) * z
            return rotation(hi, shift) * exp((-im * (hi-lo) / hbar) * K) * rotation(lo, shift)'
        end

        lo, hi = -0.21, 2T + 0.38
        V = last(models)
        expected = exact_gate(lo, hi)
        gate = matrix(propagator(V, (lo, hi)))
        @test norm(gate - expected) < 2e-3
        @test matrix(propagator(V, (hi, lo))) ≈ gate' atol=1e-10
        @test gate' * gate ≈ unit atol=1e-10
        @test matrix(V.micromotion(0.17 + T)) ≈ matrix(V.micromotion(0.17)) atol=1e-10

        spacing = hbar * ω
        quasienergies(M) = sort(mod.(eigvals(Hermitian((M + M') / 2)) .+ spacing/2, spacing) .- spacing/2)
        exact_quasienergies = (spacing/2 - hypot(g, spacing/2 - drift)) * z
        @test quasienergies(last(heff)) ≈ quasienergies(exact_quasienergies) atol=5e-4
        for origin in (0.0, 0.43)
            F = floquet_magnus(H; time=t, period=T, order=4, origin, hbar)
            @test quasienergies(last(heff)) ≈ quasienergies(matrix(F.hamiltonian)) atol=5e-4
            @test norm(matrix(propagator(F, (lo, hi))) - gate) < 2e-3
        end

        shift = -0.54
        shifted = drift * q.Z + g * (cos(θ(t) + shift) * q.X + sin(θ(t) + shift) * q.Y)
        shifted_model = van_vleck(shifted; time=t, period=T, order=2, hbar)
        @test matrix(shifted_model.hamiltonian) ≈ last(heff) atol=1e-10
        @test matrix(shifted_model.kick(0.17)) ≈ matrix(V.kick(0.17 + shift/ω)) atol=1e-10
        @test norm(matrix(propagator(shifted_model, (lo, hi))) - exact_gate(lo, hi; shift)) < 2e-3

        iq = drift * q.Z + amplitude * (cos(θ(t))*q.X + sin(θ(t))*q.Y) +
             quadrature * (-sin(θ(t))*q.X + cos(θ(t))*q.Y)
        symbolic = van_vleck(iq; time=t, period=T, order=1, hbar)
        plan = compile(propagator(symbolic, (a, b)), q, operators;
                       free_parameters=(a, b, amplitude, quadrature))
        @test norm(plan(lo, hi, 0.204, -0.083) - exact_gate(lo, hi, 0.204, -0.083)) < 0.012
        @test plan(lo, hi, 0.0, 0.0) ≈ exact_gate(lo, hi, 0.0, 0.0) atol=1e-10
    end

    @testset "Commuting and static limits" begin
        H_commuting = (0.15 + 0.25cos(θ(t))) * q.Z
        V = van_vleck(H_commuting; time=t, period=T, order=2, hbar)
        @test matrix(V.hamiltonian) ≈ 0.15z atol=1e-12
        @test matrix(V.kick(0.27)) ≈ (0.25sin(θ(0.27)) / (hbar*ω)) * z atol=1e-12
        @test norm(matrix(V.micromotion(0.0)) - unit) > 0.01
        lo, hi = -0.31, T + 0.22
        integral = 0.15(hi-lo) + 0.25(sin(θ(hi)) - sin(θ(lo))) / ω
        @test matrix(propagator(V, (lo, hi))) ≈ exp((-im * integral / hbar)*z) atol=1e-10
        @test matrix(propagator(V, (lo, lo))) ≈ unit atol=1e-12

        static = van_vleck(0.13q.Z; time=t, period=T, order=2, hbar)
        @test matrix(static.hamiltonian) ≈ 0.13z
        @test matrix(static.kick(0.3)) == zeros(2, 2)
        @test matrix(static.micromotion(0.3)) == unit
        @test matrix(propagator(static, (lo, hi))) ≈ exp((-im * 0.13(hi-lo) / hbar) * z)
        zero_model = van_vleck(0 * q.Z; time=t, period=T, order=0, hbar)
        @test matrix(zero_model.hamiltonian) == zeros(2, 2)
        @test matrix(propagator(zero_model, (lo, hi))) == unit
    end

    @testset "Input validation" begin
        drive = cos(ω*t) * q.X
        for invalid_period in (0, -T, Inf)
            @test_throws ArgumentError van_vleck(drive; time=t, period=invalid_period)
        end
        for invalid_order in (-1, 3, 1.5)
            @test_throws ArgumentError van_vleck(drive; time=t, period=T, order=invalid_order)
        end
        @test_throws ArgumentError van_vleck(drive; time=t, period=T, max_terms=0)
        @test_throws ArgumentError van_vleck(drive; time=t+1, period=T)
        @test_throws ArgumentError van_vleck(im * drive; time=t, period=T)
        @test_throws ArgumentError van_vleck(exp(-t^2) * drive; time=t, period=T)
        @test_throws ArgumentError van_vleck(cos((ω + 1e-9)*t) * q.X; time=t, period=T)
    end
end
