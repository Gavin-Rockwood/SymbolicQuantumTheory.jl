using LinearAlgebra: Diagonal, diag
using Symbolics: @variables, Symbolics

@testset "Static Schrieffer–Wolff" begin
    @algebra SWQubit begin
        @operator X Z
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => z(1 - n)
        end
    end
    (; X, Z, z) = SWQubit
    g = 1 // 100
    result = schrieffer_wolff(Z, X + Z; basis=z, parameter=g)
    @test result.discarded_order == 3
    @test operator_matrix(result.generator_coefficients[1], z) == [0 1//2; -1//2 0]
    @test operator_matrix(result.generator_coefficients[2], z) == [0 -1//2; 1//2 0]
    @test operator_matrix(result.hamiltonian_coefficients[3], z) == Diagonal([1//2, -1//2])

    S = Float64.(operator_matrix(result.generator, z))
    @test S' ≈ -S
    W = exp(S)
    H = [1 + g g; g -1 - g]
    @test W * H * W' ≈ operator_matrix(result.effective_hamiltonian, z) atol=3g^3
    @test W * [0 -im; im 0] * W' ≈ operator_matrix(transform(im * X * Z, result), z) atol=3g^3
    @test W * [1 0; 0 -1] * W' ≈ operator_matrix(transform(Z, result), z) atol=3g^3

    @test operator_matrix(frame_transform(Z, X + Z, result), z) ==
          operator_matrix(result.effective_hamiltonian, z)
    @test_throws ArgumentError frame_transform(Z + g * (X + Z), result)

    # Exact square root and rotation angle for Z + g X.
    fourth = schrieffer_wolff(Z, X; basis=z, parameter=g, order=4)
    expected = (Z, 0 * Z, (1//2) * Z, 0 * Z, (-1//8) * Z)
    @test map(A -> operator_matrix(A, z), fourth.hamiltonian_coefficients) ==
          map(A -> operator_matrix(A, z), expected)
    @test operator_matrix(fourth.generator_coefficients[3], z) == [0 -1//6; 1//6 0]
    @test operator_matrix(fourth.generator_coefficients[4], z) == zeros(2, 2)
    @test operator_matrix(fourth.effective_hamiltonian, z) ≈
          Diagonal([sqrt(1 + g^2), -sqrt(1 + g^2)]) atol=g^6

    floating = schrieffer_wolff(0.3 * Z, 0.17 * X + 0.13 * Z; basis=z, parameter=0.01, order=4)
    @test operator_matrix(floating.generator_coefficients[1], z)[1, 2] ≈ 0.17 / 0.6
    @test maximum(abs, operator_matrix(floating.effective_hamiltonian, z) -
                       Diagonal(diag(operator_matrix(floating.effective_hamiltonian, z)))) < 1e-15
    tiny = schrieffer_wolff(Z, 1e-20 * X; basis=z)
    @test operator_matrix(tiny.generator_coefficients[1], z)[1, 2] == 5e-21

    @test_throws ArgumentError schrieffer_wolff(X, Z; basis=z)
    @test_throws ArgumentError schrieffer_wolff(Z, im * X; basis=z)
    @test_throws ArgumentError schrieffer_wolff(Z, X; basis=z, labels=[0])
    @test_throws DomainError schrieffer_wolff(0 * Z, X; basis=z)
    @test_throws ArgumentError schrieffer_wolff(Z, X; basis=z, max_terms=3)
    same = schrieffer_wolff(0 * Z, X; basis=z, blocks=(1, 1), order=1)
    @test operator_matrix(same.hamiltonian_coefficients[2], z) == [0 1; 1 0]

    @variables Δ λ
    @test_throws ArgumentError schrieffer_wolff(Δ * Z, X; basis=z, parameter=λ)
    relations = extend(Relations(), Assumption(2Δ, Nonzero()))
    @test_throws ArgumentError schrieffer_wolff(λ * Z, X; basis=z, parameter=λ)
    symbolic = schrieffer_wolff(Δ * Z, X; basis=z, parameter=λ, relations)
    @test iszero(Symbolics.simplify(operator_matrix(symbolic.generator_coefficients[1], z)[1, 2] - 1/(2Δ)))

    for replay in (frame_transform(Δ * Z, X, symbolic), frame_transform(Δ * Z + λ * X, symbolic))
        delta = operator_matrix(replay - symbolic.effective_hamiltonian, z)
        @test all(value -> iszero(Symbolics.simplify(value)), delta)
    end
    @test_throws ArgumentError transform(λ * Z, symbolic)

    a, b = SWQubit(:sw_a), SWQubit(:sw_b)
    basis = (a.z, b.z)
    resonant = schrieffer_wolff(a.Z + b.Z, a.X * b.X; basis, blocks=(1, 2, 2, 3))
    @test operator_matrix(resonant.hamiltonian_coefficients[2], basis)[2, 3] == 1
    @test operator_matrix(resonant.hamiltonian_coefficients[3], basis) == Diagonal([1//4, 0, 0, -1//4])
    # The degenerate middle pair is coupled only via an intermediate state.
    via_intermediate = a.X + b.X * (a.Z + a.Z * a.Z) * (1//2)
    @test schrieffer_wolff(a.Z + b.Z, via_intermediate; basis, order=1).order == 1
    @test_throws DomainError schrieffer_wolff(a.Z + b.Z, via_intermediate; basis)
end

@testset "Algebraic and finite SW agree on a declared two-level model" begin
    @algebra SWLadder begin
        @hermitian Z
        @operator U D
        @adjoints begin
            U => D
        end
        @commutators begin
            [Z, U] => -2U
            [Z, D] => 2D
            [U, D] => -Z
        end
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action U => (1 - n) * z(1 - n)
            @action D => n * z(1 - n)
        end
    end
    (; Z, U, D, z) = SWLadder
    @variables g
    H0, V = Z, Z + U + D
    finite = schrieffer_wolff(H0, V; basis=z, parameter=g, order=4)
    algebraic = schrieffer_wolff(H0, V; parameter=g, order=4)
    ctx = SymbolicQuantumTheory._transition_context(H0 + V, Relations(), 4096)
    same(A, B) = SymbolicQuantumTheory._transition_zero(ctx, A - B, 4)

    # The exact rotation angle and energy are atan(g/(1+g))
    # and sqrt((1+g)^2+g^2). Compare both representations to their series.
    generator_weights = (1//2, -1//2, 1//3, 0)
    hamiltonian_weights = (1, 1, 1//2, -1//2, 3//8)
    @test all(same(A, c*(D-U)) for (A, c) in zip(algebraic.generator_coefficients, generator_weights))
    @test all(same(A, c*Z) for (A, c) in zip(algebraic.hamiltonian_coefficients, hamiltonian_weights))
    @test all(operator_matrix(A, z) == [0 c; -c 0]
              for (A, c) in zip(finite.generator_coefficients, generator_weights))
    @test all(operator_matrix(A, z) == Diagonal([c, -c])
              for (A, c) in zip(finite.hamiltonian_coefficients, hamiltonian_weights))

    @test same(frame_transform(H0 + g*V, algebraic), algebraic.effective_hamiltonian)
    sin_angle = g - g^2 + g^3/2 + g^4/2
    cos_angle = 1 - g^2/2 + g^3 - 9g^4/8
    @test same(transform(Z, algebraic), cos_angle*Z - sin_angle*(U+D))
end
