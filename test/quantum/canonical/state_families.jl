using Symbolics: @variables

@testset "Basis identity and explicit selection" begin
    H = HilbertSpace(:basis_qubit; dimension=2)
    @algebra Qubit H begin
        @operator X Z
        @derived pair = X * Z
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => z(1 - n)
        end
        @basis x(n ∈ 0:1) begin
            @eigen X => 1 - 2n
            @action Z => x(1 - n)
        end
    end
    z0, x0 = Qubit.z(0), Qubit.x(0)
    generic = ket((0,), H)
    selected, tuple_selected = ket(0, Qubit; basis=:z), ket((0,), Qubit; basis=:z)
    @test selected == tuple_selected == z0
    @test selected.algebra === Qubit
    @test hash(z0) == hash(selected) == hash(tuple_selected)
    for lower in (identity, generate_map, ket_vector)
        entries = map(lower, (z0, selected, tuple_selected, generic, x0))
        @test length(Dict(value => i for (i, value) in pairs(entries))) == 3
        @test hash(entries[1]) == hash(entries[2]) == hash(entries[3])
    end
    @test z0' != x0'
    @test ket(basis_vector(H, 1)) != z0
    @test ket_vector(ket(0, ComplexField())) == 0
    @test_throws UndefKeywordError ket(0, Qubit)
    @test_throws ArgumentError ket(0, H; basis=:z)
    for name in (:missing, :X, :pair)
        @test_throws ArgumentError ket(0, Qubit; basis=name)
    end
    callable = QAlgebra(H; families=(custom=n -> ket((n,), H),))
    @test_throws ArgumentError ket(0, callable; basis=:custom)
    @test_throws ArgumentError ket(2, Qubit; basis=:z)
    @test_throws ArgumentError ket((0, 0), Qubit; basis=:z)
    @test_throws ArgumentError begin
        @algebra WrongSize H begin
            @basis z(n ∈ 0:1) begin end
            @basis x(n ∈ 0:2) begin end
        end
    end

    @variables n m
    @test ket(n, Qubit; basis=:z) == Qubit.z(n)
    @test simplify(ket(n, Qubit; basis=:z)' * Qubit.z(n)) == 1
    @test !(simplify(Qubit.z(n)' * Qubit.z(m)) isa Number)
    for v in (generic, ket(:ψ, H))
        @test simplify(Qubit.Z * v) == Qubit.Z * v
        @test !(simplify(v' * z0) isa Number)
    end
    ψ = ket(:ψ, H)
    general_action = QExpr(generate_map(Qubit.Z)) * ψ
    general_rule = QAlgebra(H; actions=(general_action => 2 * ψ,))
    @test simplify(general_action, general_rule) == 2 * ψ

    @algebra ReverseQubit H begin
        @operator X Z Route
        @basis x(n ∈ 0:1) begin
            @eigen X => 1 - 2n
            @action Z => x(1 - n)
            @action Route => z(n)
        end
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => z(1 - n)
        end
    end
    @test ReverseQubit.z(0) != z0
    @test_throws ArgumentError Qubit.Z * ReverseQubit.z(0)
    @test simplify(ReverseQubit.Route * ReverseQubit.x(1)) == ReverseQubit.z(1)
    @test simplify(generate_map(ReverseQubit.Route * ReverseQubit.x(1)), ReverseQubit.core) ==
          generate_map(ReverseQubit.z(1))
    for model in (Qubit, ReverseQubit)
        z, x = model.z(0), model.x(0)
        @test simplify(model.Z * z) == z
        @test simplify(model.X * z) == model.z(1)
        @test simplify(model.X * x) == x
        @test simplify(model.Z * x) == model.x(1)
        @test simplify(model.x(1)' * model.Z * x) == 1
        @test simplify(x' * model.X' * x) == 1
        @test simplify(model.x(0)' * model.x(1)) == 0
        Z, plain_x = generate_map(model.Z), QExpr(generate_map(x))
        @test simplify(QExpr(Z) * plain_x, model) == model.x(1)
        @test simplify(generate_map(model.Z * x), model.core) == generate_map(model.x(1))
        @test evaluate(Z, ket_vector(x), model.core) == ket_vector(model.x(1))
        @test evaluate(inner_product(H), (ket_vector(x), ket_vector(model.x(1))), model.core) == 0
        @test !(evaluate(inner_product(H), (ket_vector(z), ket_vector(x)), model.core) isa Number)
        @test_throws DimensionMismatch quantum_role(z * x)

        cross = z' * x
        unresolved = simplify(cross)
        @test !(unresolved isa Number)
        amplitude = (1 // 2) + (1 // 2) * im
        scope = extend(Relations(), Equation(cross, QExpr(amplitude)))
        @test simplify(cross, scope) == amplitude
        @test isequal(simplify(cross), unresolved)
    end

    q1, q2 = Qubit(:basis_left), Qubit(:basis_right)
    joint = q1.z(0) * q2.x(0)
    @test ket(0, q1; basis=:z) == q1.z(0) != q2.z(0)
    @test codomain(joint) == Set((q1.space, q2.space))
    @test simplify(q2.Z * joint) == q1.z(0) * q2.x(1)
    @test squared_norm(joint) == 1
end

@testset "Basis declarations survive independent rule and schema overrides" begin
    gain = 2
    upper = 1
    @algebra Levels begin
        @operator N
        @basis level(n ∈ 0:upper) begin
            @eigen N => gain * n
        end
    end
    shifted = Levels(Levels.space; gain=3)
    enlarged = Levels(Levels.space; upper=2)
    @test Levels.level(1) == shifted.level(1)
    @test hash(Levels.level(1)) == hash(shifted.level(1))
    @test Levels.level(1) != enlarged.level(1)
    @test expectation(ket(1, Levels; basis=:level), Levels.N) == 2
    @test expectation(ket(1, shifted; basis=:level), shifted.N) == 3
    @test expectation(Levels.level(1), Levels.N) == 2
    @test_throws ArgumentError Levels.N * shifted.level(1)
    @test_throws ArgumentError Levels.level(2)
    @test enlarged.level(2) == ket(2, enlarged; basis=:level)

    @algebra Symbols begin
        @basis tags(label ∈ (:ground, :excited)) begin end
    end
    @test ket(:ground, Symbols; basis=:tags) == Symbols.tags(:ground)
    @test ket(:ground, Symbols.space) != Symbols.tags(:ground)
end
