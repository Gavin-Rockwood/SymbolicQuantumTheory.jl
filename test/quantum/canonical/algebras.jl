using Symbolics: @variables

@testset "Local algebra identity" begin
    @algebra IdentityMode begin
        @operator A :hermitian
    end
    first_mode, second_mode = IdentityMode(:first_identity), IdentityMode(:second_identity)
    @test hasproperty(first_mode, :I)
    @test :I in propertynames(first_mode, true)
    @test !haskey(first_mode.operators, :I)
    @test is_identity_operator(first_mode.I)
    @test first_mode.I.algebra === first_mode
    @test generate_map(first_mode.I) == identitymap(first_mode.space)
    @test generate_map(second_mode.I) == identitymap(second_mode.space)
    @test first_mode.I != second_mode.I
    @test generate_map(3 + first_mode.A) == generate_map(3 * first_mode.I + first_mode.A)
    @test generate_map(first_mode.A + 3) == generate_map(first_mode.A + 3 * first_mode.I)
    @test !hasproperty(QAlgebra(), :I)
    @test_throws ArgumentError QAlgebra().I
    @test_throws ArgumentError QAlgebra(first_mode.space; operators=(I=operator(:I, first_mode.space),))
    @test_throws ArgumentError macroexpand(@__MODULE__, :(@algebra ReservedIdentity begin
        @operator I
    end))
end

@testset "Identity on an expression's endpoints" begin
    @test :qidentity in names(SymbolicQuantumTheory)
    @test :qeye ∉ names(SymbolicQuantumTheory)
    @test SymbolicQuantumTheory.qeye === qidentity
    @algebra EyeMode HilbertSpace(:eye; dimension=2, pairing=:transition) begin
        @operator Z :hermitian
    end
    q, r = EyeMode(:eye_q), EyeMode(:eye_r)
    @test qidentity(q.Z + 3) == q.I
    @test qidentity(q.Z).algebra === q
    @test simplify(adjoint(qidentity(q.Z))) == qidentity(q.Z)
    @test generate_map(qidentity(q.Z)) == generate_map(q.I)
    @test coefficient(q.Z + 3, qidentity(q.Z)) == 3
    H = q.Z + r.Z + 3
    @test qidentity(H) == q.I * r.I
    @test domain(qidentity(H)) == codomain(qidentity(H)) == Set((q.space, r.space))
    @test coefficient(H, qidentity(H)) == 3
    @test get(coefficients(H), qidentity(H), 0) == 3
    @test get(coefficients(q.Z + r.Z), qidentity(q.Z + r.Z), 0) == 0
    @test coefficient(q.Z + r.Z, qidentity(q.Z + r.Z)) == 0
    @test qidentity(QExpr(3)) == QExpr(1)
    ψ, ϕ = ket(:ψ, q.space), ket(:ϕ, r.space)
    @test qidentity(ψ' * ψ) == QExpr(1)
    @test_throws ArgumentError qidentity(ψ)
    @test_throws ArgumentError qidentity(ψ')
    @test_throws ArgumentError qidentity(ψ * ϕ')
end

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
    @test satisfies(generate_map(Jz), SelfAdjoint())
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

    @test interpret(J₊ * J₋ * up, spin) == generate_map(ℏ^2 * up)
    @test simplify(generate_map(J₊ * J₋), spin.core) == generate_map(ℏ^2 * up * up')
    @test simplify(generate_map(J₊ * down), spin.core) == generate_map(ℏ * up)
    @test evaluate(generate_map(J₊), ket_vector(down), spin.core) == ket_vector(ℏ * up)

    alternate = QAlgebra(; actions=(J₊ * down => 3 * up,))
    @test simplify(J₊ * down, alternate) == 3 * up
    @test simplify(J₊ * down, spin) == ℏ * up
    @test simplify(J₊ * down, QAlgebra()) == J₊ * down
    @test !hasprop(generate_map(J₊), Idempotent())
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
    premise = Assumption(generate_map(A), Property(:enabled))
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

@testset "Prepared fixed rules preserve scopes and replacement guarantees" begin
    H = HilbertSpace(:prepared_rules; dimension=2)
    A, B, C, D = map(name -> operator(name, H), (:A, :B, :C, :D))
    ψ = ket(:ψ, H)
    lhs = A * B
    premise = Assumption(generate_map(A), Property(:enabled))
    rules = (RewriteRule(lhs, C; premises=(premise,)), lhs => D)
    algebra = QAlgebra(H; products=rules)
    scope = extend(Relations(), premise)
    @test algebra.products === rules
    @test simplify(lhs * ψ, algebra) == D * ψ
    @test simplify(lhs * ψ, algebra, scope) == C * ψ
    @test simplify(lhs * ψ, algebra) == D * ψ
    @test simplify(generate_map(lhs), algebra.core, scope) == generate_map(C)

    map_lhs = generate_map(lhs)
    protected = extend(Relations(), Assumption(map_lhs, Injective()))
    @test simplify(lhs, algebra, protected) == lhs
    # Mathematically equal compositions can carry different guarantees.
    constructed = QExpr(map_lhs)
    decorated = QExpr(Map(map_lhs.method, map_lhs.arguments, map_lhs.space,
                          map_lhs.signature, (map_lhs.properties..., Injective())))
    direct = QAlgebra(H; products=(constructed => D,))
    @test isequal(constructed, decorated)
    @test simplify(constructed, direct) == D
    @test satisfies(generate_map(simplify(decorated, direct)), Injective())

    gain = 2
    @algebra Fixed H begin
        @operator X Y
        @products begin
            X * X => gain * Y
        end
    end
    overridden = Fixed(; gain=3)
    @test simplify(Fixed.X * Fixed.X) == 2 * Fixed.Y
    @test simplify(overridden.X * overridden.X) == 3 * overridden.Y
    @test simplify(Fixed.X * Fixed.X) == 2 * Fixed.Y
    @test_throws ArgumentError Fixed.X * overridden.X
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
    @test evaluate(generate_map(J₊), ket_vector(down), symbolic_spin.core) == ket_vector(ℏ * up)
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
    (; Shift, Count, state) = shift_algebra
    gain = 3
    start, middle, endpoint = state(0), state(1), state(2)
    @test start != ket((0,), H)
    @test start == ket((0,), shift_algebra; basis=:state)
    @test hash(start) == hash(ket((0,), shift_algebra; basis=:state))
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
    out_of_range = ket((3,), H)
    primitive = generate_map(start)
    decorated = QExpr(Map(identity, primitive.arguments, primitive.space, primitive.signature,
                          (primitive.properties..., Normalized())))
    alternate_signature = QExpr(Map(identity, primitive.arguments, primitive.space,
                                    Signature((ComplexField(),)), primitive.properties))
    @test simplify(Shift * unrelated) == Shift * unrelated
    @test simplify(Shift * wrong_arity) == Shift * wrong_arity
    @test simplify(Shift * out_of_range) == Shift * out_of_range
    @test simplify(Shift * decorated) == Shift * decorated
    @test simplify(Shift * alternate_signature) == Shift * alternate_signature
    @variables x y
    unknown_overlap = state(x)' * state(y)
    @test simplify(unknown_overlap) == delta(x, y)

    vector = ket_vector(start)
    @test evaluate(generate_map(Shift), vector, shift_algebra.core) == ket_vector(2 * middle)
    @test simplify(generate_map(Shift * start), shift_algebra.core) == generate_map(2 * middle)
    @test evaluate(inner_product(H), (vector, ket_vector(middle)), shift_algebra.core) == 0

    @algebra another H begin
        @operator Other
        @basis other(n ∈ 0:2) begin
            @eigen Other => n
        end
    end
    @test_throws ArgumentError Shift * another.other(0)
    @test_throws ArgumentError simplify(Shift * start, another)
end

@testset "Composed operator annotations" begin
    @algebra AnnotatedQubit{CanonicalQuantumMechanics} begin
        @unitary @hermitian X Y
        @hermitian @unitary Z
        @unitary, @hermitian W, P
        @hermitian H
        @unitary U
        @operator A
        @basis spin(n ∈ 0:1) begin
            @action X => spin(1 - n)
            @eigen H => n
        end
        @products begin
            Z * Z => 1
            Z' * Z => 1
            Z * Z' => 1
        end
    end

    identity = operator(identitymap(AnnotatedQubit.space))
    for op in (AnnotatedQubit.X, AnnotatedQubit.Y, AnnotatedQubit.Z,
               AnnotatedQubit.W, AnnotatedQubit.P)
        primitive = generate_map(op)
        @test satisfies(primitive, Unitary())
        @test satisfies(primitive, SelfAdjoint())
        @test simplify(op') == op
        @test simplify(op * op) == identity
        @test simplify(op' * op) == identity
    end

    left, right = AnnotatedQubit(:annotated_left), AnnotatedQubit(:annotated_right)
    @test left.space != right.space
    @test simplify(left.X * left.X) == operator(identitymap(left.space))
    @test simplify(right.X' * right.X) == operator(identitymap(right.space))
    @test simplify(left.X' * left.spin(0)) == left.spin(1)
    @test simplify(right.X * right.spin(1)) == right.spin(0)
    @test simplify(left.H * left.spin(1)) == left.spin(1)
    @test simplify(left.H') == left.H
    @test simplify(left.H' * left.spin(1)) == left.spin(1)
    @test satisfies(generate_map(left.H), SelfAdjoint())
    @test !satisfies(generate_map(left.H), Unitary())
    @test satisfies(generate_map(left.U), Unitary())
    @test !satisfies(generate_map(left.U), SelfAdjoint())
    @test !satisfies(generate_map(left.A), Unitary())
    @test !satisfies(generate_map(left.A), SelfAdjoint())
    @test simplify(generate_map(left.X * left.X), left.core) == identitymap(left.space)

    @algebra InferredInvolution begin
        @unitary, @hermitian X
    end
    @algebra InferredHermitian begin
        @hermitian H
    end
    @test InferredInvolution isa QAlgebra{CanonicalQuantumMechanics}
    @test InferredHermitian isa QAlgebra{CanonicalQuantumMechanics}
    @test simplify(InferredInvolution.X * InferredInvolution.X) ==
          operator(identitymap(InferredInvolution.space))
    @test satisfies(generate_map(InferredHermitian.H), SelfAdjoint())
end

@testset "Invalid composed operator annotations" begin
    for declaration in (
        :(@algebra InvalidAnnotations begin @unitary @hermitian end),
        :(@algebra InvalidAnnotations begin @unitary @hermitian X() end),
        :(@algebra InvalidAnnotations begin @unitary @unitary X end),
        :(@algebra InvalidAnnotations begin @hermitian @hermitian X end),
        :(@algebra InvalidAnnotations begin @operator @unitary X end),
        :(@algebra InvalidAnnotations begin @unitary, @hermitian, X end),
        :(@algebra InvalidAnnotations begin
            @unitary @hermitian X
            @basis level(n ∈ ℤ) begin
                @action X => level(n + 1)
            end
        end),
        :(@algebra InvalidAnnotations begin
            @unitary @hermitian X
            @operator Y
            @adjoints begin
                X => Y
            end
        end),
    )
        @test_throws ArgumentError macroexpand(@__MODULE__, declaration)
    end

    @test_throws ArgumentError begin
        @algebra ConflictingSquare begin
            @unitary @hermitian X
            @products begin
                X * X => -1
            end
        end
    end
end

@testset "Removed observable annotation names its replacement" begin
    for declaration in (
        :(@algebra RemovedAnnotation begin @observable X end),
        :(@algebra RemovedAnnotation begin @unitary @observable X end),
        :(@algebra RemovedAnnotation begin @unitary, @observable X end),
    )
        @test_throws r"@hermitian" macroexpand(@__MODULE__, declaration)
    end
end

@testset "Instance-local operator order" begin
    @algebra OrderedBareBoson begin
        @operator a
        @order a' a
    end
    @test OrderedBareBoson.order == (OrderedBareBoson.a', OrderedBareBoson.a)
    @test all(entry -> entry.algebra === OrderedBareBoson, OrderedBareBoson.order)
    @test hasproperty(OrderedBareBoson, :order)
    mode = OrderedBareBoson(:ordered_mode)
    @test mode.order == (mode.a', mode.a)
    @test all(entry -> entry.algebra === mode, mode.order)
    @test mode.order != OrderedBareBoson.order
    @test isempty(QAlgebra().order)
    attached = with_family(mode, StateFamily(:ordered_levels, mode.space, 0:1))
    @test attached.order == (attached.a', attached.a)
    @test all(entry -> entry.algebra === attached, attached.order)
    rebuilt = attached(:ordered_copy)
    @test rebuilt.order == (rebuilt.a', rebuilt.a)
    @test all(entry -> entry.algebra === rebuilt, rebuilt.order)

    @algebra OrderedPartners begin
        @operator a b
        @adjoints a => b
        @order a' a
    end
    @test OrderedPartners.order == (OrderedPartners.b, OrderedPartners.a)

    for declaration in (
        :(@algebra InvalidOrder begin @operator a; @order end),
        :(@algebra InvalidOrder begin @operator a; @order b a end),
        :(@algebra InvalidOrder begin @operator a; @order a*a end),
        :(@algebra InvalidOrder begin @operator a; @order a a end),
        :(@algebra InvalidOrder begin @operator a; @order a; @order a' end),
        :(@algebra InvalidOrder begin @hermitian a; @order a a' end),
        :(@algebra InvalidOrder begin @operator a b; @adjoints a => b; @order a' b end),
    )
        @test_throws ArgumentError macroexpand(@__MODULE__, declaration)
    end
end
