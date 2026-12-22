using LinearAlgebra: Diagonal, I, norm
using Symbolics: @variables

@algebra TransitionTestMode begin
    @hermitian N
    @operator a create unknown
    @adjoints begin
        a => create
    end
    @commutators begin
        [N, a] => -a
        [N, create] => create
        [a, create] => 1
    end
    @products begin
        create * a => N
    end
end

@testset "Algebraic Schrieffer–Wolff" begin
    SQT = SymbolicQuantumTheory
    @variables Ea Eb g
    x, y, z = TransitionTestMode(:x), TransitionTestMode(:y), TransitionTestMode(:z)
    H0 = Ea * x.N + Eb * y.N
    T = x.create * y.a
    V = T + T'
    Δ = Ea - Eb
    facts = extend(Relations(), Assumption(Δ, Nonzero()))
    ctx = SQT._algebraic_sw_backend(H0, V, facts, (), 4096)
    same(A, B) = SQT._transition_zero(ctx, A - B, 4)
    @test same(SQT._transition_bracket(ctx, H0, T, 1), Δ * T)
    @test same(SQT._transition_bracket(ctx, T, T', 2), x.N - y.N)
    @test same(SQT._transition_bracket(ctx, y.a * x.create, T', 2), x.N - y.N)
    @test same(SQT._transition_bracket(ctx, z.unknown, x.a, 1), 0 * H0)
    @test !same(SQT._transition_bracket(ctx, x.unknown, x.a, 1), 0 * H0)
    @test_throws ArgumentError SQT._transition_split(ctx, x.unknown, 1)

    sw = schrieffer_wolff(H0, V; parameter=g, order=2, relations=facts)
    @test sw.basis === nothing
    @test same(sw.generator, (g / Δ) * (T - T'))
    @test same(sw.effective_hamiltonian, H0 + (g^2 / Δ) * (x.N - y.N))
    @test same(transform(x.N, sw), x.N - (g / Δ) * V - (g^2 / Δ^2) * (x.N - y.N))
    @test same(frame_transform(H0 + g * V, sw), sw.effective_hamiltonian)
    # Independently conjugate exact fixed-number sectors, including vacuum.
    # The basis orders the states by the occupation of the first mode.
    coupling = 0.005
    energy_a, energy_b = 3, 1
    gap = energy_a - energy_b
    angle = atan(2coupling / gap) / 2
    for total in 0:2
        Nx = Diagonal(collect(0:total))
        Ny = Diagonal(collect(total:-1:0))
        unperturbed = energy_a * Nx + energy_b * Ny
        exchange = zeros(total + 1, total + 1)
        for n in 0:total-1
            exchange[n + 2, n + 1] = sqrt((n + 1) * (total - n))
        end
        U = exp(angle * (exchange - exchange'))
        exact_h = U * (unperturbed + coupling * (exchange + exchange')) * U'
        exact_n = U * Nx * U'
        @test U * U' ≈ U' * U ≈ Matrix{Float64}(I, total + 1, total + 1)
        @test exact_h ≈ exact_h'
        @test norm(exact_h - unperturbed - (coupling^2 / gap) * (Nx - Ny)) < coupling^4
        @test norm(exact_n - Nx + (coupling / gap) * (exchange + exchange') +
                   (coupling^2 / gap^2) * (Nx - Ny)) < coupling^3
    end

    @test_throws ArgumentError schrieffer_wolff(H0, V; parameter=g)
    @test_throws ArgumentError schrieffer_wolff(H0, V; parameter=g, relations=facts, max_terms=1)

    degenerate = schrieffer_wolff(x.N + y.N, V; parameter=g)
    @test same(degenerate.generator, 0 * H0)
    @test same(degenerate.effective_hamiltonian, x.N + y.N + g * V)
    resonance = extend(Relations(), Equation(Δ, zero(Δ)))
    @test same(schrieffer_wolff(H0, V; parameter=g, relations=resonance).generator, 0 * H0)

    contradictory = extend(resonance, Assumption(Δ, Nonzero()))
    @test_throws ArgumentError schrieffer_wolff(H0, V; parameter=g, relations=contradictory)
    competing = extend(facts, RewriteRule(x.N * x.a - x.a * x.N, -2 * x.a))
    @test_throws ArgumentError schrieffer_wolff(H0, V; parameter=g, relations=competing)
    reversed_facts = extend(Relations(), Assumption(-Δ, Nonzero()))
    @test same(schrieffer_wolff(H0, V; parameter=g, relations=reversed_facts).generator, sw.generator)

    shifted = schrieffer_wolff(H0, V + x.N; parameter=g, relations=facts)
    @test same(shifted.generator_coefficients[2], (-1 / Δ^2) * (T - T'))

    high = schrieffer_wolff(H0, V; parameter=g, order=4, relations=facts)
    @test same(high.generator_coefficients[3], (-4 / (3 * Δ^3)) * (T - T'))
    @test same(high.hamiltonian_coefficients[5], (-1 / Δ^3) * (x.N - y.N))
    @test all(same(a, b) for (a, b) in zip(sw.hamiltonian_coefficients, high.hamiltonian_coefficients))

    pair = x.create * y.create
    total = x.N + y.N
    charge_facts = extend(facts, Assumption(Ea + Eb, Nonzero()),
                          Assumption(2Ea, Nonzero()), Assumption(2Eb, Nonzero()))
    retained = schrieffer_wolff(H0, V + pair + pair'; parameter=g, conserve=(total,), relations=charge_facts)
    @test same(retained.hamiltonian_coefficients[2], V)
    @test same(retained.generator_coefficients[1], (1 / (Ea + Eb)) * (pair - pair'))
    @test_throws ArgumentError schrieffer_wolff(x.N - y.N, pair + pair'; parameter=g, conserve=(total,))
    @test schrieffer_wolff(y.N, V + pair + pair'; parameter=g, order=1, conserve=(total,)).order == 1
    @test_throws ArgumentError schrieffer_wolff(y.N, V + pair + pair'; parameter=g, order=2, conserve=(total,))
end
