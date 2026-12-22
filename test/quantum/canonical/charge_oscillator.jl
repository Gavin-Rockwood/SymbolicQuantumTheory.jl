using Symbolics: @variables

@testset "Unitary translation on the integer charge basis" begin
    @algebra Charge begin
        @operator N
        @unitary S
        @derived jump = (S + S') / 2
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + 1)
        end
    end

    (; N, S, jump, charge) = Charge
    H = codomain(generate_map(charge(0)))
    @test satisfies(generate_map(S), Unitary())
    @test simplify(S' * S) == operator(identitymap(H))
    @test simplify(S * S') == operator(identitymap(H))
    @test simplify(S' * S * charge(2)) == charge(2)
    @test simplify(S * S' * charge(2)) == charge(2)
    @test simplify(N * charge(-2)) == -2 * charge(-2)
    @test simplify(S * charge(-2)) == charge(-1)
    @test simplify(S' * charge(-2)) == charge(-3)
    @test simplify(jump * charge(2)) == (1 // 2) * charge(3) + (1 // 2) * charge(1)
    @test isequal(simplify(charge(3)' * jump * charge(2)), 1 // 2)
    @test isequal(simplify(charge(1)' * jump * charge(2)), 1 // 2)
    @test simplify(charge(2)' * jump * charge(2)) == 0
    @test_throws ArgumentError charge(1 // 2)
    @test_throws ArgumentError charge(im)
    @test_throws DivideError S / 0

    @variables n
    @test simplify(S * charge(n)) == charge(n + 1)
    @test simplify(S' * charge(n)) == charge(n - 1)
    @test simplify(S' * S * charge(n)) == charge(n)
    @test simplify(S * S' * charge(n)) == charge(n)
    @test simplify(charge(n)' * charge(n + 1)) == 0

    shift = generate_map(S)
    inverse = generate_map(S')
    @test evaluate(shift, ket_vector(charge(-2)), Charge.core) == ket_vector(charge(-1))
    @test evaluate(inverse, ket_vector(charge(3)), Charge.core) == ket_vector(charge(2))
    @test simplify(inverse ∘ shift, Charge.core) == identitymap(H)
    @test simplify(shift ∘ inverse, Charge.core) == identitymap(H)
    charge_two = ket_vector(charge(2))
    raised = evaluate(shift, charge_two, Charge.core)
    lowered = evaluate(inverse, charge_two, Charge.core)
    @test evaluate(generate_map(jump), charge_two, Charge.core) == (1 // 2) * (raised + lowered)
    @test ket_vector(simplify(jump * charge(2))) == (1 // 2) * raised + (1 // 2) * lowered
    @test simplify(commutator(N, S) * charge(2)) == charge(3)
    @test simplify(commutator(N, S) * charge(n)) == charge(n + 1)

    outside = ket(:outside, H)
    @test simplify(S' * outside) == S' * outside
    unbound = QExpr(shift) * QExpr(generate_map(charge(2)))
    @test simplify(unbound) === unbound
    @test simplify(unbound, Charge) == charge(3)
end

@testset "Inverse translation needs a unitary declaration" begin
    @algebra Ordinary begin
        @operator T Reverse
        @adjoints begin
            T => Reverse
        end
        @basis sample(n ∈ ℤ) begin
            @action T => sample(n + 1)
        end
    end

    (; T, sample) = Ordinary
    @test !satisfies(generate_map(T), Unitary())
    @test simplify(T * sample(0)) == sample(1)
    inverse_action = T' * sample(1)
    @test simplify(inverse_action) == inverse_action
    @test simplify(T' * T) == T' * T

    finite = HilbertSpace(:finite_lattice; dimension=2)
    @test_throws ArgumentError begin
        @algebra BadCharges finite begin
            @operator A
            @basis bad_charge(n ∈ ℤ) begin
                @eigen A => n
            end
        end
        BadCharges.bad_charge(0)
    end
    @test_throws ArgumentError begin
        @algebra BadNumbers finite begin
            @operator B
            @basis bad_number(n ∈ ℕ₀) begin
                @eigen B => n
            end
        end
        BadNumbers.bad_number(0)
    end
    conflicting = :(@algebra Conflicting finite begin
        @operator A B C
        @adjoints begin
            A => B
            A => C
        end
    end)
    @test_throws ArgumentError macroexpand(@__MODULE__, conflicting)
end

@testset "Formal oscillator adjoints and number-basis actions" begin
    @algebra Oscillator begin
        @operator N a create
        @adjoints begin
            a => create
        end
        @basis number(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * number(n - 1)
            @action create => sqrt(n + 1) * number(n + 1)
        end
    end

    (; N, a, create, number) = Oscillator
    H = codomain(generate_map(number(0)))
    @test simplify(a') == create
    @test simplify(create') == a
    @test generate_map(a') == generate_map(create)
    @test !isbounded(generate_map(a))
    @test !isbounded(generate_map(create))
    unbound_lowering = QExpr(generate_map(a))
    @test_throws ArgumentError generate_map(unbound_lowering')
    @test simplify(N * number(3)) == 3 * number(3)
    @test simplify(a' * number(3)) == 2 * number(4)
    @test simplify(a * number(4)) == 2 * number(3)
    @test simplify(number(4)' * a' * number(3)) == 2
    @test simplify(number(2)' * a * number(2)) == 0
    @test_throws ArgumentError number(-1)
    @test_throws ArgumentError number(3 // 2)

    killed = simplify(a * number(0))
    @test quantum_role(killed) === :ket
    @test ket_vector(killed) == zero(H)
    @test evaluate(generate_map(a), ket_vector(number(0)), Oscillator.core) == zero(H)
    @test evaluate(generate_map(a'), ket_vector(number(3)), Oscillator.core) == ket_vector(2 * number(4))

    for n in (0, 2, 3)
        state = number(n)
        first_order = simplify(state' * a * a' * state)
        second_order = simplify(state' * a' * a * state)
        @test isequal(first_order, n + 1)
        @test isequal(second_order, n)
        @test isequal(first_order - second_order, 1)
    end
end

@testset "Derived oscillator number and explicit adjoint action" begin
    @algebra DerivedOnlyBoson begin
        @operator a
        @derived N = a' * a
    end
    @test DerivedOnlyBoson.N == DerivedOnlyBoson.a' * DerivedOnlyBoson.a
    @test !isbounded(generate_map(DerivedOnlyBoson.a))
    @test_throws ArgumentError generate_map(DerivedOnlyBoson.a')

    @algebra AdjointOnlyBoson begin
        @operator a
        @basis fock(n ∈ ℕ₀) begin
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end
    @test simplify(AdjointOnlyBoson.a' * AdjointOnlyBoson.fock(3)) == 2 * AdjointOnlyBoson.fock(4)
    @test_throws ArgumentError generate_map(AdjointOnlyBoson.a')

    @algebra IntegerBoson begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℤ) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end

    @algebra NonnegativeBoson begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end

    for model in (IntegerBoson, NonnegativeBoson)
        (; a, N, fock) = model
        @test N == a' * a
        @test !isbounded(generate_map(a))
        @test_throws ArgumentError generate_map(a')
        @test_throws ArgumentError generate_map(QExpr(generate_map(a))')
        @test simplify(N * fock(3)) == simplify(a' * a * fock(3)) == 3 * fock(3)
        @test simplify(a' * fock(3)) == 2 * fock(4)
        @test simplify(fock(4)' * a' * fock(3)) == 2
        @test simplify(a' * fock(0)) == fock(1)
        lowered_vacuum = simplify(a * fock(0))
        @test quantum_role(lowered_vacuum) === :ket
        @test ket_vector(lowered_vacuum) == zero(model.space)
        @test ket_vector(simplify(N * fock(0))) == zero(model.space)
    end
    (; a, N, fock) = NonnegativeBoson
    @test quantum_role(N) === :operator
    @test quantum_role(a') === :operator
    @test action(NonnegativeBoson, a', fock(3)) == 2 * fock(4)
    @test operator_matrix(N, fock; labels=0:1) == [0 0; 0 1]
    other_operator = operator(:other_oscillator_observable, NonnegativeBoson.space)
    replaced = substitute(other_operator, other_operator => a + a')
    @test simplify(replaced * fock(0)) == fock(1)
    quadratic = substitute(other_operator * other_operator, other_operator => a + a')
    @test simplify(fock(0)' * quadratic * fock(0)) == 1
    spare = NonnegativeBoson(:spare)
    joint = fock(2) * spare.fock(0)
    @test simplify(N * joint) == 2 * joint
    @test_throws ArgumentError fock(-1)
end
