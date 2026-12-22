@testset "Operator guarantees transfer only within the equation scope" begin
    F = ComplexField()
    H = InnerProductSpace(VectorSpace(:H, F), :standard;
                          properties=(FiniteDimensional(F, 2),))
    as_unitary(name) = Map(name, End(H); properties=(Unitary(),))
    A, B, D = as_unitary.((:A, :B, :D))
    C = Map(:C, End(H))
    AB = A ∘ B
    expression = D ∘ AB
    named = Equation(AB, C)
    R = extend(Relations(), named)

    @test satisfies(AB, Unitary())
    @test satisfies(expression, Unitary())
    @test !satisfies(C, Unitary(), R)
    @test !satisfies(D ∘ C, Unitary(), R)
    @test first(substitute(expression, AB, C, Relations())) === expression

    for tree in (D ∘ (A ∘ B), (D ∘ A) ∘ B)
        result, extended = substitute(tree, AB, C, R)
        @test result == D ∘ C
        @test satisfies(C, Unitary(), extended)
        @test satisfies(result, Unitary(), extended)
        @test !hasprop(C, Isometry())
        @test !hasprop(C, Coisometry())
        @test !satisfies(C, Unitary(), R)
        @test isempty(R.assumptions)
        @test !satisfies(result, Unitary())
    end

    local_mark = Assumption(expression, SelfAdjoint())
    local_scope = extend(R, local_mark)
    result, extended = substitute(expression, AB, C, local_scope)
    @test result == D ∘ C
    @test satisfies(result, SelfAdjoint(), extended)
    @test satisfies(result, Unitary(), extended)
    @test !satisfies(C, SelfAdjoint(), extended)
    @test !satisfies(result, SelfAdjoint(), local_scope)
    @test !hasprop(C, SelfAdjoint())
    @test !hasprop(result, SelfAdjoint())
end

@testset "Canonical composite guarantees agree with explicit maps" begin
    H = HilbertSpace(:composite_evidence; dimension=2)
    U = operator(:declared_unitary, H; properties=(Unitary(),))
    V = operator(:scoped_unitary, H)
    us, vs = generate_map(U), generate_map(V)
    product = U * V
    formal_product = us ∘ vs
    facts = extend(Relations(), Assumption(vs, Unitary()))
    @test !satisfies(product, Unitary())
    @test !satisfies(formal_product, Unitary())
    @test satisfies(product, Unitary(), facts)
    @test satisfies(formal_product, Unitary(), facts)
    @test !satisfies(product, Unitary())

    state = ket(basis_vector(H, 1))
    normalized = U * state
    @test satisfies(normalized, Normalized())
    @test simplify(normalized' * normalized) == 1
    @test satisfies(generate_map(normalized), Normalized())
end
