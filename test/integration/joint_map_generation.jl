@testset "Generating core maps for joint quantum expressions" begin
    @algebra GeneratorCharge begin
        @operator N
        @unitary S
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + 1)
        end
    end
    q1, q2, q3 = GeneratorCharge(:generate_q1), GeneratorCharge(:generate_q2), GeneratorCharge(:generate_q3)
    H1, H2, H3 = q1.space, q2.space, q3.space
    C = ComplexField()
    T = indexed_tensor(H1 => H1, H2 => H2)
    k1, k2 = q1.charge(2), q2.charge(3)
    ψ = k1 * k2
    x1, x2 = ket_vector(k1), ket_vector(k2)
    x = indexed_tensor(H1 => x1, H2 => x2)
    N1, N2 = generate_map(q1.N), generate_map(q2.N)
    local_rules = tensor_rules(T, H1 => q1.core, H2 => q2.core)

    product = generate_map(q1.N * q2.N)
    @test product == generate_map(q2.N * q1.N)
    @test product == indexed_tensor(H1 => N1, H2 => N2)
    @test interpret(q1.N * q2.N) == product
    @test domain(product) == codomain(product) == T
    @test evaluate(product, x, local_rules) == ket_vector(simplify(q1.N * q2.N * ψ)) == 6 * x

    weighted = generate_map(q1.N + 10 * q2.N)
    @test weighted == embed(N1, T, H1) + 10 * embed(N2, T, H2)
    @test evaluate(weighted, x, local_rules) == 32 * x
    @test evaluate(weighted, x, local_rules) == ket_vector(simplify((q1.N + 10 * q2.N) * ψ))
    @test evaluate(weighted, x) != 32 * x

    ket_map = generate_map(ψ)
    @test domain(ket_map) == C
    @test codomain(ket_map) == T
    @test ket_map == generate_map(k2 * k1)
    @test ket_map(1) == ket_vector(ψ) == x
    @test ket_map(2) == 2 * x

    partial = generate_map(q1.S * k2)
    @test domain(partial) == H1
    @test codomain(partial) == T
    @test partial isa Map
    @test evaluate(partial, x1, local_rules) ==
          indexed_tensor(H1 => ket_vector(q1.charge(3)), H2 => x2)
    @test ket_vector(3 * ψ) == 3 * x
    summed = generate_map((q1.N + q2.N) * ψ)
    @test evaluate(summed, 1, local_rules) == ket_vector(simplify((q1.N + q2.N) * ψ)) == 5 * x
    partial_sum = generate_map((q1.N + q2.N) * k1)
    @test domain(partial_sum) == H2
    @test evaluate(partial_sum, x2, local_rules) == 5 * x
    bra_map = generate_map(ψ')
    @test domain(bra_map) == T
    @test codomain(bra_map) == C
    overlap_map = generate_map(ψ' * ψ)
    @test domain(overlap_map) == codomain(overlap_map) == C
    @test simplify(ψ' * ψ) == 1
    @test domain(generate_map((q1.S * k2)')) == T
    @test codomain(generate_map((q1.S * k2)')) == H1

    shifted = generate_map(q1.S * q2.S')
    @test shifted == indexed_tensor(H1 => generate_map(q1.S), H2 => generate_map(q2.S'))
    expected = indexed_tensor(H1 => ket_vector(q1.charge(3)), H2 => ket_vector(q2.charge(2)))
    @test evaluate(shifted, x, local_rules) == expected
    @test expected == ket_vector(simplify(q1.S * q2.S' * ψ))
    left_shifted = indexed_tensor(H1 => ket_vector(q1.charge(3)), H2 => x2)
    @test evaluate(generate_map(q1.N * q2.N * q1.S), x, local_rules) == 9 * left_shifted
    @test evaluate(generate_map(q1.S * q2.N * q1.N), x, local_rules) == 6 * left_shifted

    tri = indexed_tensor(H1 => H1, H2 => H2, H3 => H3)
    three = generate_map(q3.N * q1.N * q2.N)
    @test three == indexed_tensor(H1 => N1, H2 => N2, H3 => generate_map(q3.N))
    @test domain(three) == codomain(three) == tri
    x3 = ket_vector(q3.charge(4))
    xyz = indexed_tensor(H1 => x1, H2 => x2, H3 => x3)
    tri_rules = tensor_rules(tri, H3 => q3.core, H1 => q1.core, H2 => q2.core)
    @test codomain(generate_map(q3.charge(4) * ψ)) == tri
    @test evaluate(three, xyz, tri_rules) == 24 * xyz

    @test_throws DimensionMismatch generate_map(k1 * q1.charge(3))
    @test_throws DimensionMismatch generate_map(k1 + k2)
    @test_throws DimensionMismatch generate_map(q1.S * k2 + ψ)
end

@testset "Joint maps distinguish a physical scalar field from the tensor unit" begin
    C = ComplexField()
    H = HilbertSpace(:generate_other; dimension=2)
    T = indexed_tensor(C => C, H => H)
    k = ket(:physical_scalar, C)
    h = ket(basis_vector(H, 1))
    @test domain(generate_map(k * h)) == C
    @test codomain(generate_map(k * h)) == T
    @test Set(tensor_factors(T)) == Set(tensor_factors(codomain(generate_map(h * k))))
    @test domain(generate_map((k * h)')) == T
    @test codomain(generate_map((k * h)')) == C
end

@testset "Generated joint basis maps evaluate exact coefficients" begin
    C = ComplexField()
    H1 = HilbertSpace(:generate_basis_1; dimension=2)
    H2 = HilbertSpace(:generate_basis_2; dimension=2)
    x, x_other = basis_vector(H1, 1), basis_vector(H1, 2)
    y = basis_vector(H2, 2)
    ψ = ket(x) * ket(y)
    orthogonal = indexed_tensor(H1 => x_other, H2 => y)
    v = indexed_tensor(H1 => x, H2 => y)
    T = indexed_tensor(H1 => H1, H2 => H2)

    @test generate_map(ψ)(1) == v
    @test generate_map(ψ')(v) == 1
    @test generate_map(ψ')(orthogonal) == 0
    @test generate_map(ψ' * ψ)(1) == 1
    @test generate_map(ψ' * ψ)(3 + 2im) == 3 + 2im
    @test interpret(ψ' * ψ) == 1
    @test generate_map(ψ * ψ')(v) == v
    @test generate_map(ψ * ψ')(orthogonal) == zero(T)
    @test ket_vector(ψ + 2 * ψ) == 3 * v
    @test domain(generate_map(ψ' * ψ)) == C

    @test generate_map(QExpr(2))(3) == 6
    overlap = ket(x)' * ket(x)
    spectator = operator(:spectator_identity, H2; properties=(Unitary(),))
    @test generate_map((overlap + overlap) * spectator)(y) ==
          2 * generate_map(spectator)(y)
end

@testset "Joint generation honors declared formal adjoints" begin
    @algebra FormalJointAdjoint begin
        @operator L R
        @adjoints begin
            L => R
        end
    end
    x, y = FormalJointAdjoint(:formal_left), FormalJointAdjoint(:formal_right)
    @test generate_map((x.L * y.L)') == generate_map(x.R * y.R)
end

@testset "Joint generation respects restricted local domains" begin
    C = ComplexField()
    H = HilbertSpace(:generate_restricted)
    K = HilbertSpace(:generate_spectator)
    D = dense_domain(H, VectorSpace(:generate_dense_core, C))
    A = operator(Map(:restricted, Hom(D, H)))
    ψ, ϕ = ket(:ψ, H), ket(:ϕ, K)

    @test_throws DimensionMismatch generate_map(A * ϕ)
    condition = Assumption(ket_vector(ψ), Membership(D))
    application = A * ψ * ϕ
    @test condition in domain_conditions(generate_map(application))
    denied = extend(Relations(), Assumption(condition.subject, Not(condition.property)))
    @test_throws ArgumentError generate_map(application, denied)
end
