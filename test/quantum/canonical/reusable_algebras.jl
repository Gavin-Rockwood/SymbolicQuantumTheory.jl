@testset "Reusing a named charge declaration on new spaces" begin
    @algebra Charge begin
        @operator N
        @unitary S
        @derived jump = (S + S') / 2
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + 1)
        end
    end

    q1, q2 = Charge(:q1), Charge(:q2)
    supplied_space = HilbertSpace(:supplied)
    supplied = Charge(supplied_space)
    next = q1(:next)
    @test q1 isa QAlgebra{CanonicalQuantumMechanics}
    repeated = Charge(:q1)
    @test q1 == repeated
    @test hash(q1) == hash(repeated)
    @test simplify(Charge(:q1).S * Charge(:q1).charge(0)) == q1.charge(1)
    @test q1.space != q2.space
    @test q1.space != Charge.space
    @test q2.space != Charge.space
    @test supplied.space === supplied_space
    @test next.space != q1.space
    @test next.space != Charge.space

    for model in (Charge, q1, q2, supplied, next)
        (; N, S, jump, charge) = model
        @test domain(generate_map(N)) == codomain(generate_map(N)) == model.space
        @test domain(generate_map(S)) == codomain(generate_map(S)) == model.space
        @test codomain(generate_map(charge(2))) == model.space
        @test keys(model.operators) == (:N, :S)
        @test keys(model.families) == (:charge,)
        @test keys(model.derived) == (:jump,)
        @test satisfies(generate_map(S), Unitary())
        @test simplify(N * charge(-2)) == -2 * charge(-2)
        @test simplify(S * charge(2)) == charge(3)
        @test simplify(S' * charge(2)) == charge(1)
        @test simplify(S' * S) == operator(identitymap(model.space))
        @test simplify(S * S') == operator(identitymap(model.space))
        @test isequal(simplify(charge(3)' * jump * charge(2)), 1 // 2)
        @test evaluate(generate_map(S'), ket_vector(charge(3)), model.core) == ket_vector(charge(2))
    end
    partial = q1.S * q2.charge(2)
    @test domain(partial) == Set((q1.space,))
    @test codomain(partial) == Set((q1.space, q2.space))
    @test quantum_role(partial) === :map
    @test simplify(partial * q1.charge(1)) == q1.charge(2) * q2.charge(2)
    original_partial = Charge.S * q1.charge(2)
    @test domain(original_partial) == Set((Charge.space,))
    @test codomain(original_partial) == Set((Charge.space, q1.space))
    @test simplify(original_partial * Charge.charge(1)) == Charge.charge(2) * q1.charge(2)
    @test_throws ArgumentError Charge(:invalid_capture; missing=2)
    @test_throws ArgumentError Charge(HilbertSpace(:real; field=RealField()))
end

@testset "Captured scalars and formal adjoints survive instantiation" begin
    H = HilbertSpace(:origin; dimension=2)
    gain = 2
    @algebra Ladder H begin
        @operator L R D
        @derived weighted = gain * D
        @commutators begin
            [D, R] => gain * R
        end
        @adjoints begin
            L => R
        end
        @basis basis_state(n ∈ 0:1) begin
            @eigen D => gain * n
            @action L => n == 0 ? 0 : gain * basis_state(n - 1)
            @action R => n == 1 ? 0 : gain * basis_state(n + 1)
        end
    end
    gain = 7

    copied = Ladder(:copied)
    overridden = Ladder(:overridden; gain=3)
    inherited = overridden(:inherited)
    @test hasprop(copied.space, FiniteDimensional(ComplexField(), 2))
    for (model, expected) in ((Ladder, 2), (copied, 2), (overridden, 3), (inherited, 3))
        (; L, R, D, weighted, basis_state) = model
        @test simplify(L') == R
        @test simplify(R') == L
        @test simplify(L * basis_state(1)) == expected * basis_state(0)
        @test simplify(L' * basis_state(0)) == expected * basis_state(1)
        @test simplify(D * basis_state(1)) == expected * basis_state(1)
        @test simplify(weighted * basis_state(1)) == expected^2 * basis_state(1)
        @test simplify(commutator(D, R)) == expected * R
        @test evaluate(generate_map(L'), ket_vector(basis_state(0)), model.core) ==
              ket_vector(expected * basis_state(1))
    end
    @test gain == 7
    @test_throws ArgumentError Ladder(:nonscalar; gain=basis_vector(H, 1))
end

@testset "Remapping a rule-only quantum algebra" begin
    H, K = HilbertSpace(:source_rules; dimension=2), HilbertSpace(:target_rules; dimension=2)
    A, ψ = operator(:A, H), ket(:ψ, H)
    @algebra rules begin
        @products begin
            A * A => 1
        end
        @actions begin
            A * ψ => -1 * ψ
        end
    end
    B, φ = operator(:B, K), ket(:φ, K)
    remapped = rules(; A=B, ψ=φ)
    @test simplify(A * A, rules) == operator(identitymap(H))
    @test simplify(A * ψ, rules) == -1 * ψ
    @test simplify(B * B, remapped) == operator(identitymap(K))
    @test simplify(B * φ, remapped) == -1 * φ
    @test evaluate(generate_map(B), ket_vector(φ), remapped.core) == ket_vector(-1 * φ)
    @test simplify(B * φ, rules) == B * φ
    @test simplify(A * ψ, remapped) == A * ψ
    @test_throws ArgumentError rules(; unrelated=B)
    @test simplify(B * φ, remapped()) == -1 * φ

    @algebra scoped_rules H begin
        @actions begin
            A * ψ => -1 * ψ
        end
    end
    @test_throws DimensionMismatch scoped_rules(; A=B, ψ=φ)
    scoped = scoped_rules(; H=K, A=B, ψ=φ)
    @test scoped.space === K
    @test simplify(B * φ, scoped) == -1 * φ
    @test simplify(B * φ, scoped()) == -1 * φ
    @test_throws DimensionMismatch simplify(A * ψ, scoped)
end
