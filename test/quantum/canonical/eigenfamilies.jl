using Symbolics: @variables

@testset "Spectral laws and independent family evidence" begin
    H = HilbertSpace(:spectral_evidence; dimension=3)
    @algebra Spectra H begin
        @operator A
        @hermitian B
        @derived energy = A + B
        @family states(n ∈ 0:1) begin
            @action B => states(1 - n)
        end
        @family normalized_states(n ∈ 0:1) begin
            @normalized
        end
        @family orthonormal_states(n ∈ 0:1) begin
            @orthonormal
        end
        @eigenfamily degenerate(n ∈ ℕ₀) begin
            @eigen A => 2
        end
        @eigenfamily distinct(n ∈ 0:1) begin
            @eigen A => n
        end
        @eigenfamily observed(n ∈ 0:1) begin
            @eigen B => n
        end
        @eigenfamily shifted_observed(n ∈ 0:1) begin
            @eigen B => n + 1
        end
        @eigenfamily normalized_levels(n ∈ 0:1) begin
            @normalized
            @eigen A => n
        end
        @eigenfamily coupled(n ∈ 0:1) begin
            @eigen energy => n + 1
        end
    end

    p, d, e = Spectra.states, Spectra.degenerate, Spectra.distinct
    A = Spectra.A
    @test simplify(A * p(0)) == A * p(0)
    @test simplify(Spectra.B * p(0)) == p(1)
    @test simplify(Spectra.energy * Spectra.coupled(1)) == 2 * Spectra.coupled(1)
    @test !satisfies(p(0), Nonzero())
    @test satisfies(d(0), Nonzero())
    @test satisfies(generate_map(d(0)), Nonzero())
    @test !(squared_norm(p(0)) isa Number)
    @test !(simplify(p(0)' * p(1)) isa Number)
    @test simplify(A * d(4)) == 2 * d(4)
    @test !(squared_norm(d(0)) isa Number)
    @test !(simplify(d(0)' * d(1)) isa Number)
    @test evaluate(generate_map(A), ket_vector(d(1)), Spectra.core) == ket_vector(2 * d(1))
    @test !(evaluate(inner_product(H), (ket_vector(d(0)), ket_vector(d(1))), Spectra.core) isa Number)

    n, o, t = Spectra.normalized_states, Spectra.orthonormal_states, Spectra.normalized_levels
    @test squared_norm(n(0)) == squared_norm(o(0)) == squared_norm(t(0)) == 1
    @test !(simplify(n(0)' * n(1)) isa Number)
    @test simplify(o(0)' * o(1)) == 0
    @test evaluate(inner_product(H), (ket_vector(o(0)), ket_vector(o(1))), Spectra.core) == 0
    @test simplify(A * t(1)) == t(1)
    for name in (:states, :normalized_states, :orthonormal_states, :degenerate, :distinct)
        @test_throws ArgumentError ket(0, Spectra; basis=name)
    end

    distinct_overlap = e(0)' * e(1)
    degenerate_overlap = d(0)' * d(1)
    unresolved = simplify(distinct_overlap)
    @test !(unresolved isa Number)
    self_adjoint = extend(Relations(), Assumption(generate_map(A), SelfAdjoint()))
    @test simplify(distinct_overlap, self_adjoint) == 0
    @test !(simplify(degenerate_overlap, self_adjoint) isa Number)
    @test isequal(simplify(distinct_overlap), unresolved)
    arguments = (ket_vector(e(0)), ket_vector(e(1)))
    @test evaluate(inner_product(H), arguments, Spectra.core, self_adjoint) == 0
    @test !(evaluate(inner_product(H), arguments, Spectra.core) isa Number)
    observed = Spectra.observed
    @test satisfies(generate_map(Spectra.B), SelfAdjoint())
    @test simplify(observed(0)' * observed(1)) == 0
    @test evaluate(inner_product(H), (ket_vector(observed(0)), ket_vector(observed(1))), Spectra.core) == 0
    shifted = Spectra.shifted_observed
    @test simplify(observed(0)' * shifted(0)) == 0
    @test !(simplify(observed(1)' * shifted(0)) isa Number)
    overlap_scope = extend(Relations(), Equation(degenerate_overlap, QExpr(1 // 2)))
    @test simplify(degenerate_overlap, overlap_scope) == 1 // 2
    @test !(simplify(degenerate_overlap) isa Number)

    @variables n₁ n₂
    symbolic_overlap = e(n₁)' * e(n₂)
    @test !(simplify(symbolic_overlap, self_adjoint) isa Number)
    different_labels = extend(self_adjoint, Assumption(n₁ - n₂, Nonzero()))
    @test simplify(symbolic_overlap, different_labels) == 0
    @test !(simplify(symbolic_overlap, self_adjoint) isa Number)

    other = Spectra(:spectral_spectator)
    joint = d(1) * other.orthonormal_states(0)
    @test simplify(A * joint) == 2 * joint
    @test !(squared_norm(joint) isa Number)
    spectator = other.orthonormal_states(0)
    joint_overlap = (e(0) * spectator)' * (e(1) * spectator)
    @test !(simplify(joint_overlap) isa Number)
    @test simplify(joint_overlap, self_adjoint) == 0

    @test_throws ArgumentError begin
        @algebra MissingEigenvalue begin
            @eigenfamily states(n ∈ 0:1) begin end
        end
    end
    @test_throws ArgumentError begin
        @algebra OversizedSubset H begin
            @family states(n ∈ 0:3) begin
                @orthonormal
            end
        end
    end
end

@testset "Dependent spectral labels on a space of unspecified dimension" begin
    @algebra AngularSpectrum begin
        @operator A
        @eigenfamily angular(j ∈ HalfIntegers(0), m ∈ -j:1:j) begin
            @eigen A => m
        end
        @eigenfamily zero_modes(n ∈ ℕ₀) begin
            @eigen A => n - n
        end
    end
    @variables j m
    angular = AngularSpectrum.angular(j, m)
    @test simplify(AngularSpectrum.A * angular) == m * angular
    @test !(squared_norm(angular) isa Number)
    @test_throws ArgumentError AngularSpectrum.angular(3 // 2, 0)
    @variables n
    zero_action = simplify(AngularSpectrum.A * AngularSpectrum.zero_modes(n))
    @test quantum_role(zero_action) === :ket
    @test ket_vector(zero_action) == zero(AngularSpectrum.space)
end

@testset "Standalone spectral declarations and explicit zero rejection" begin
    H = HilbertSpace(:spectral_standalone; dimension=3)
    A, B = operator(:A, H), operator(:B, H)
    energy = A + B
    generic = StateFamily(:reference, H, 0:2; normalized=true)
    levels = EigenFamily(:level, energy, 0:2, n -> n)
    @test squared_norm(generic(0)) == 1
    @test !(simplify(generic(0)' * generic(1)) isa Number)
    @test_throws ArgumentError StateFamily(:too_many, H, 0:3; orthonormal=true)
    @test simplify(energy * levels(2)) == 2 * levels(2)
    @test !(squared_norm(levels(2)) isa Number)
    @test_throws ArgumentError levels(3)

    @algebra Original H begin
        @operator A B
        @derived energy = A + B
    end
    original = Original
    attached = with_family(original, levels)
    @test !hasproperty(original, :level)
    @test simplify(attached.energy * attached.level(2)) == 2 * attached.level(2)
    @test_throws ArgumentError original.energy * attached.level(2)
    @test_throws ArgumentError ket(2, attached; basis=:level)
    different = EigenFamily(:level, energy, 0:1, n -> 2n)
    @test_throws ArgumentError with_family(attached, different)
    rebuilt = attached(:spectral_rebuilt)
    @test rebuilt.space != attached.space
    @test simplify(rebuilt.energy * rebuilt.level(2)) == 2 * rebuilt.level(2)
    @test codomain(generate_map(rebuilt.level(2))) == rebuilt.space

    ψ = eigenket(:spectral_state, energy, 4)
    @test simplify(energy * ψ) == 4 * ψ
    @test !(squared_norm(ψ) isa Number)
    unit = ket(basis_vector(H, 1); properties=(Normalized(),))
    marked = eigenket(unit, energy, 4)
    @test squared_norm(marked) == 1
    @test simplify(energy * marked) == 4 * marked
    @test_throws ArgumentError eigenket(ket(zero(H)), energy, 4)
    @test_throws ArgumentError eigenket(ket(:unverified, H), energy, 4)
    @test_throws ArgumentError eigenket(:invalid, operator(:observable, H; properties=(SelfAdjoint(),)), im)

    infinite = HilbertSpace(:restricted_spectrum)
    dense = dense_domain(infinite, VectorSpace(:spectral_domain, ComplexField()))
    restricted = operator(Map(:restricted, Hom(dense, infinite)))
    @test_throws ArgumentError EigenFamily(:restricted, restricted, 0:2, n -> n)
end

include("spectral_sums.jl")
