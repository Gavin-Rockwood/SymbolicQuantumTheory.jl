using Symbolics: @variables

@testset "Spin-half rules lower to a scoped core algebra" begin
    H = HilbertSpace(:spin; dimension=2)
    Jz = observable(:Jz, H)
    J₊ = operator(:J₊, H)
    J₋ = J₊'
    up, down = ket(:up, H), ket(:down, H)
    ℏ = 2
    @algebra spin begin
        @products begin
            J₊ * J₋ => ℏ^2 * up * up'
            J₋ * J₊ => ℏ^2 * down * down'
        end
        @actions begin
            Jz * up => (ℏ // 2) * up
            Jz * down => (-ℏ // 2) * down
            J₊ * down => ℏ * up
            J₊ * up => 0
            J₋ * up => ℏ * down
            J₋ * down => 0
            up' * down => 0
            down' * up => 0
            up' * up => 1
            down' * down => 1
        end
        @commutators begin
            [Jz, J₊] => ℏ * J₊
        end
    end

    @test spin isa QAlgebra{CanonicalQuantumMechanics}
    @test spin.core isa Algebra
    @test length(spin.products) == 2
    @test length(spin.actions) == 10
    @test length(spin.commutators) == 1
    @test satisfies(interpret_map(Jz), SelfAdjoint())
    @test simplify(J₊ * J₋, spin) == ℏ^2 * up * up'
    @test simplify(J₊ * J₋ * up, spin) == ℏ^2 * up
    @test simplify(J₊ * (J₋ * up), spin) == ℏ^2 * up
    @test simplify(Jz * down, spin) == (-ℏ // 2) * down
    @test action(spin, J₊, down) == ℏ * up
    @test simplify(up' * up, spin) == 1
    @test simplify(up' * down, spin) == 0
    @test simplify(up' * J₊ * down, spin) == ℏ
    @test simplify(commutator(Jz, J₊), spin) == ℏ * J₊

    killed = simplify(J₊ * up, spin)
    @test killed isa QExpr{CanonicalQuantumMechanics}
    @test quantum_role(killed) === :ket
    @test ket_vector(killed) == zero(H)

    @test interpret(J₊ * J₋ * up, spin) == interpret_map(ℏ^2 * up)
    @test simplify(interpret_map(J₊ * J₋), spin.core) == interpret_map(ℏ^2 * up * up')
    @test simplify(interpret_map(J₊ * down), spin.core) == interpret_map(ℏ * up)
    @test evaluate(interpret_map(J₊), ket_vector(down), spin.core) == ket_vector(ℏ * up)

    alternate = QAlgebra(; actions=(J₊ * down => 3 * up,))
    @test simplify(J₊ * down, alternate) == 3 * up
    @test simplify(J₊ * down, spin) == ℏ * up
    @test simplify(J₊ * down, QAlgebra()) == J₊ * down
    @test !hasprop(interpret_map(J₊), Idempotent())
end

@testset "Quantum rules preserve roles and local premises" begin
    H = ComplexField()
    up, down = ket(:up, H), ket(:down, H)
    A, B = operator(:A, H), operator(:B, H)
    @test_throws DimensionMismatch QAlgebra(; actions=(A * up => up',))
    @test_throws DimensionMismatch QAlgebra(; actions=(up' * up => A,))
    @test_throws ArgumentError QAlgebra(; actions=(A * up => 2,))
    real_space = HilbertSpace(:real; field=RealField(), dimension=1)
    @test_throws ArgumentError QAlgebra(real_space)
    other = HilbertSpace(:other; dimension=1)
    @test_throws DimensionMismatch QAlgebra(; actions=(A * up => ket(:other, other),))
    @test_throws DimensionMismatch QAlgebra(; products=(A * B => operator(:other, other),))
    @test_throws DimensionMismatch QAlgebra(; products=(up * up => A,))

    lhs = A * up
    premise = Assumption(interpret_map(A), Property(:enabled))
    rule = RewriteRule(lhs, down; premises=(premise,))
    conditional = QAlgebra(; actions=(rule,))
    @test simplify(lhs, conditional) == lhs
    @test simplify(lhs, conditional, extend(Relations(), premise)) == down
    @test simplify(lhs, conditional) == lhs

    unit_rule = QAlgebra(; products=(A * B => 1,))
    @test simplify(A * B, unit_rule) == operator(identitymap(H))
    @test simplify(A * B * up, unit_rule) == up

    cycle = QAlgebra(; products=(A * B => B * A, B * A => A * B))
    @test_throws ArgumentError simplify(A * B, cycle)
    chain = QAlgebra(; products=(A * B => B * A, B * A => A))
    @test simplify(A * B, chain) == A
    @test_throws ArgumentError simplify(A * B, chain; max_steps=1)
end

@testset "The same macro still builds a core algebra" begin
    V = Space(:V)
    M = Map(:M, V, V)
    x, y = Point(V, :x), Point(V, :y)
    @algebra core_only begin
        @products begin
            M ∘ M => identitymap(V)
        end
        @actions begin
            M(x) => y
        end
    end
    @test core_only isa Algebra
    @test simplify(M ∘ M, core_only) == identitymap(V)
    @test evaluate(M, x, core_only) == y
end

@testset "Real symbolic coefficients remain in spin rules" begin
    H = HilbertSpace(:symbolic_spin; dimension=2)
    up, down = ket(:↑, H), ket(:↓, H)
    J₊ = operator(:J₊, H)
    Jz = observable(:Jz, H)
    @variables ℏ
    @algebra symbolic_spin begin
        @products begin
            J₊ * J₊' => ℏ^2 * up * up'
        end
        @actions begin
            Jz * up => (ℏ / 2) * up
            J₊ * down => ℏ * up
            J₊' * up => ℏ * down
            up' * up => 1
        end
    end
    @test belongs(ℏ, RealField())
    @test simplify(Jz * up, symbolic_spin) == (ℏ / 2) * up
    @test simplify(J₊ * J₊' * up, symbolic_spin) == ℏ^2 * up
    @test isequal(simplify(up' * J₊ * down, symbolic_spin), ℏ)
    @test evaluate(interpret_map(J₊), ket_vector(down), symbolic_spin.core) == ket_vector(ℏ * up)
end

@testset "Scoped basis actions on a finite shift" begin
    H = HilbertSpace(:shift_basis; dimension=3)
    gain = 2
    @algebra shift_algebra H begin
        @operator Shift Count
        @basis state(n ∈ 0:2) begin
            @action Shift => n == 2 ? 0 : gain * state(n + 1)
            @eigen Count => gain * n
        end
    end
    gain = 3
    start, middle, endpoint = state(0), state(1), state(2)
    @test start == ket((0,), H)
    @test hash(start) == hash(ket((0,), H))
    first_step = simplify(Shift * start)
    @test first_step == 2 * middle
    @test simplify(Shift * first_step) == 4 * endpoint
    @test simplify(Shift * Shift * start) == 4 * endpoint
    @test ket_vector(simplify(Shift * endpoint)) == zero(H)
    @test simplify(Count * endpoint) == 4 * endpoint
    @test simplify(start' * start) == 1
    @test simplify(start' * middle) == 0
    @test_throws ArgumentError state(3)
    @test_throws DimensionMismatch simplify(start * middle)

    unrelated = ket(:outside_basis, H)
    wrong_arity = ket((0, 1), H)
    @test simplify(Shift * unrelated) == Shift * unrelated
    @test simplify(Shift * wrong_arity) == Shift * wrong_arity
    @variables x y
    unknown_overlap = state(x)' * state(y)
    @test simplify(unknown_overlap) == unknown_overlap

    vector = ket_vector(start)
    @test evaluate(interpret_map(Shift), vector, shift_algebra.core) == ket_vector(2 * middle)
    @test simplify(interpret_map(Shift * start), shift_algebra.core) == interpret_map(2 * middle)
    @test evaluate(inner_product(H), (vector, ket_vector(middle)), shift_algebra.core) == 0

    @algebra another H begin
        @operator Other
        @basis other(n ∈ 0:2) begin
            @eigen Other => n
        end
    end
    @test_throws ArgumentError Shift * other(0)
    @test_throws ArgumentError simplify(Shift * start, another)
end
