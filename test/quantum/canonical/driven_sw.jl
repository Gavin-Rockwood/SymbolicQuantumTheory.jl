using Symbolics: @variables

@testset "Harmonic Schrieffer–Wolff" begin
    @algebra DrivenSWQubit begin
        @hermitian Z
        @operator D U
        @adjoints begin
            D => U
        end
        @commutators begin
            [Z, D] => 2D
            [Z, U] => -2U
            [D, U] => Z
        end
    end
    (; Z, D, U) = DrivenSWQubit
    @variables t g ω
    same(A, B; relations=Relations()) =
        isempty(SymbolicQuantumTheory.frame_harmonics(A - B, t; relations))

    hbar = 1 // 2
    for ν in (-3, 3)
        T = exp(-im * ν * t) * D
        V = T + T'
        Δ = 2 - hbar * ν
        sw = schrieffer_wolff(Z, V; time=t, hbar, parameter=g)
        @test isequal(sw.time, t)
        @test sw.hbar == hbar
        @test same(sw.generator_coefficients[1], inv(Δ) * (T - T'))
        @test same(sw.generator_coefficients[2], 0 * Z)
        @test same(sw.hamiltonian_coefficients[2], 0 * Z)
        @test same(sw.effective_hamiltonian, (1 + g^2 / Δ) * Z)
        @test same(frame_transform(Z, V, sw), sw.effective_hamiltonian)
        @test same(frame_transform(Z + g*V, sw), sw.effective_hamiltonian)
        @test same(transform(Z, sw), Z - (2g / Δ)*V - (2g^2 / Δ^2)*Z)

        # The exact frame of F=(ν/2)Z makes the circular drive static.
        F = (ν//2) * Z
        rotating_H0 = (Δ/2) * Z
        rotating_V = D + U
        @test same(rotating_frame(Z + g*V, F; time=t, hbar), rotating_H0 + g*rotating_V)
        rotating_sw = schrieffer_wolff(rotating_H0, rotating_V; parameter=g)
        @test same(rotating_frame(sw.effective_hamiltonian, F; time=t, hbar),
                   rotating_sw.effective_hamiltonian)
    end

    T3 = exp(-3im*t) * D
    V3 = T3 + T3'
    fourth = schrieffer_wolff(Z, V3; time=t, parameter=g, order=4)
    @test same(fourth.effective_hamiltonian, (1 - g^2 + g^4) * Z)
    @test same(frame_transform(Z + g*V3, fourth), fourth.effective_hamiltonian)
    numeric = schrieffer_wolff(Z, V3; time=t, parameter=1//10)
    @test same(frame_transform(Z, V3, numeric), numeric.effective_hamiltonian)
    @test_throws ArgumentError frame_transform(Z + (1//10)*V3, numeric)

    Tplus, Tminus = exp(-im*t) * D, exp(im*t) * D
    drive = cos(t) * (D + U)
    both = schrieffer_wolff(Z, drive; time=t, parameter=g)
    @test same(both.generator_coefficients[1], (1//2)*(Tplus - Tplus') + (1//6)*(Tminus - Tminus'))
    @test same(both.generator_coefficients[2], (im*(1//6))*sin(2t)*Z)
    @test same(both.hamiltonian_coefficients[3], (1//3)*Z)
    @test same(frame_transform(Z + g*drive, both), both.effective_hamiltonian)

    resonant = exp(-2im*t) * D
    retained = resonant + resonant'
    res = schrieffer_wolff(Z, retained; time=t, parameter=g)
    @test same(res.generator, 0 * Z)
    @test same(res.effective_hamiltonian, Z + g*retained)
    @test_throws ArgumentError schrieffer_wolff(Z, retained; time=t, parameter=g, conserve=(Z,))
    empty = schrieffer_wolff(Z, 0 * retained; time=t, parameter=g)
    @test same(empty.effective_hamiltonian, Z)

    T = exp(-im*ω*t) * D
    V = T + T'
    @test_throws ArgumentError schrieffer_wolff(Z, V; time=t, parameter=g)
    relations = extend(Relations(), Assumption(2 - ω, Nonzero()))
    protected = schrieffer_wolff(Z, V; time=t, parameter=g, relations)
    @test same(protected.hamiltonian_coefficients[3], (1/(2 - ω))*Z; relations)
    @test same(frame_transform(Z + g*V, protected), protected.effective_hamiltonian; relations)
    @test same(transform(Z, protected), Z - (2g/(2 - ω))*V - (2g^2/(2 - ω)^2)*Z; relations)

    static_drive = D + U
    static = schrieffer_wolff(Z, static_drive; parameter=g)
    static_limit = schrieffer_wolff(Z, static_drive; time=t, parameter=g)
    @test same(static_limit.generator, static.generator)
    @test same(static_limit.effective_hamiltonian, static.effective_hamiltonian)
    @test_throws ArgumentError schrieffer_wolff(t * Z, V; time=t, parameter=g, relations)
    @test_throws ArgumentError schrieffer_wolff(Z, t * Z; time=t, parameter=g)
    @test_throws ArgumentError schrieffer_wolff(Z, drive; time=t, parameter=g, max_terms=1)
end
