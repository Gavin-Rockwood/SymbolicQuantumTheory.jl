using Symbolics: @variables, Num, Symbolics

@testset "Numerical quantum coefficients" begin
    @algebra NumericalBoson begin
        @operator a
        @operator D(α) :unitary
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
        end
    end
    b1, b2 = NumericalBoson(:numerical_b1), NumericalBoson(:numerical_b2)
    ψ, ϕ = b1.fock(2), b1.fock(3)
    @variables θ n
    exact_cosine, exact_sine = cos(Num(2)), sin(Num(2))

    applied = numerical(cos(b1.N) * ψ)
    @test applied == cos(2.0) * ψ
    @test applied.algebra === ψ.algebra
    @test only(find(applied, ψ)) == ψ
    @test numerical(cos(b1.N)) == cos(b1.N)
    @test numerical(cos(b1.N) + sin(b2.N)) == cos(b1.N) + sin(b2.N)
    displacement = b1.D(exact_cosine)
    @test numerical(displacement) == displacement
    @test numerical(displacement).algebra === displacement.algebra
    @test numerical(ψ' * cos(b1.N) * ψ) === cos(2.0)
    @test numerical(exact_cosine * ψ') == cos(2.0) * ψ'
    @test numerical((1 // 3) * ψ) == (1 / 3) * ψ
    @test numerical(0.25f0 * ψ) == 0.25f0 * ψ

    joint = ψ * b2.fock(1)
    @test numerical(cos(b1.N) * joint) == cos(2.0) * joint
    @test domain(numerical(cos(b1.N) * joint)) == domain(joint)
    @test codomain(numerical(cos(b1.N) * joint)) == codomain(joint)
    @test numerical(cos(b2.N) * joint) == cos(1.0) * joint

    symbolic_state = b1.fock(n)
    @test numerical(exact_cosine * symbolic_state) == cos(2.0) * symbolic_state
    @test numerical(cos(θ) * ψ) == cos(θ) * ψ
    @test numerical(substitute(cos(θ) * ψ, θ => 2)) == cos(2.0) * ψ

    split = θ * QExpr(exact_cosine) * cos(b1.N)
    @test isequal(coefficient(numerical(split)), θ * exact_cosine)
    closed_split = 0.5 * QExpr(1 // 3) * cos(b1.N)
    @test numerical(closed_split) == (0.5 / 3) * cos(b1.N)
    @test numerical(θ * exact_cosine * ψ + exact_sine * ϕ) ==
          θ * exact_cosine * ψ + sin(2.0) * ϕ

    zero_state = numerical(0 * ψ)
    @test quantum_role(zero_state) === :ket
    @test codomain(zero_state) == codomain(ψ)
    @test ket_vector(zero_state) == zero(b1.space)
    @test numerical(exact_cosine^2 * ψ + exact_sine^2 * ψ) == ψ
    @test numerical.(operator_matrix(cos(b1.N), b1.fock; labels=0:1)) ==
          [1.0 0.0; 0.0 cos(1.0)]
end

@testset "Numerical evaluation preserves formal operator syntax" begin
    @algebra NumericalWords begin
        @operator A B
    end
    A, B = NumericalWords.A, NumericalWords.B
    weight = cos(Num(2))
    expr = weight * A * B + (1 // 3) * B * A
    result = numerical(expr)
    @test result == cos(2.0) * A * B + (1 / 3) * B * A
    @test result.algebra === expr.algebra
    @test domain(result) == codomain(result) == domain(expr)
    held = cos((1 // 3) * A)
    @test numerical(held) == held
    @test numerical(weight * held) == cos(2.0) * held

    H = HilbertSpace(:numerical_dense)
    D = dense_domain(H, VectorSpace(:numerical_core, ComplexField()))
    R = operator(Map(:numerical_restricted, Hom(D, H)))
    @test domain(numerical(weight * R)) == domain(R)
    @test codomain(numerical(weight * R)) == codomain(R)
    pending = weight * R * ket(:numerical_pending, H)
    conditions = domain_conditions(generate_map(pending))
    @test !isempty(conditions)
    @test domain_conditions(generate_map(numerical(pending))) == conditions
end
