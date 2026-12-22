using Symbolics: @variables, simplify_fractions

@algebra OccupationSWMode begin
    @hermitian N
    @operator a create unresolved
    @adjoints begin
        a => create
    end
    @basis number(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * number(n - 1)
        @action create => sqrt(n + 1) * number(n + 1)
    end
end

@testset "Occupation Schrieffer–Wolff" begin
    m = OccupationSWMode(:occupation)
    @variables ω K g
    H0 = ω * m.N + (K / 2) * (m.N * m.N - m.N)
    V = m.a + m.create
    occ = (basis=m.number, levels=(0, 2))
    facts = extend(Relations(), (Assumption(ω + n*K, Nonzero()) for n in 0:3)...,
                   (Assumption(2ω + (2n+1)*K, Nonzero()) for n in 0:2)...)
    sw = schrieffer_wolff(H0, V; occupation=occ, parameter=g, order=2, relations=facts)
    element(A, i, j) = simplify(m.number(i)' * A * m.number(j), facts)
    same(a, b) = iszero(SymbolicQuantumTheory.basis_reduce(simplify_fractions(a - b)))
    H2 = sw.hamiltonian_coefficients[3]
    S1 = sw.generator_coefficients[1]
    @test same(element(H2, 0, 0), -1 / ω)
    @test same(element(H2, 2, 2), 2 / (ω + K) - 3 / (ω + 2K))
    @test same(element(S1, 1, 0), 1 / ω)
    @test same(element(S1, 0, 1), -1 / ω)
    @test same(element(S1, 3, 2), element(V, 3, 2) / (ω + 2K))
    @test frame_transform(H0 + g*V, sw) == sw.effective_hamiltonian
    @test_throws ArgumentError schrieffer_wolff(H0, V; occupation=occ, parameter=g)
    @test_throws ArgumentError schrieffer_wolff(H0, V; occupation=occ, max_terms=4)

    # The downward gap would vanish at n=0, but a|0⟩ is zero.
    vacuum = (basis=m.number, levels=(0,))
    H_safe = m.N * m.N + m.N
    safe = schrieffer_wolff(H_safe, V; occupation=vacuum, order=2)
    @test same(element(safe.hamiltonian_coefficients[3], 0, 0), -1//2)

    # With seed 0 the n=1 → 2 edge first enters the virtual stencil at degree two.
    H_resonant = 3 * m.N - m.N * m.N
    @test schrieffer_wolff(H_resonant, V; occupation=vacuum, order=1).order == 1
    @test_throws ArgumentError schrieffer_wolff(H_resonant, V; occupation=vacuum, order=2)
    # All first-order gaps are nonzero, but the generated 0 → 2 edge resonates.
    H_two_step = 2 * m.N - m.N * m.N
    @test schrieffer_wolff(H_two_step, V; occupation=vacuum, order=1).order == 1
    @test_throws ArgumentError schrieffer_wolff(H_two_step, V; occupation=vacuum, order=2)
    retained = schrieffer_wolff(H_two_step, V; occupation=vacuum, blocks=(1, 2, 1), order=2)
    @test !iszero(element(retained.hamiltonian_coefficients[3], 2, 0))

    @test_throws ArgumentError schrieffer_wolff(H0 + V, V; occupation=vacuum)
    @test_throws ArgumentError schrieffer_wolff(H_safe, V + m.unresolved; occupation=vacuum)
    @test_throws ArgumentError schrieffer_wolff(H_safe, m.a; occupation=vacuum)
    @test_throws ArgumentError schrieffer_wolff(H_safe, V; occupation=(basis=m.number, levels=(2, 2)))
    @test_throws ArgumentError schrieffer_wolff(H_safe, V; occupation=(basis=m.number, levels=(-1, 0)))
end
