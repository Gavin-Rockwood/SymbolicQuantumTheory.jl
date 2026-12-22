using Symbolics: Num, @variables

@testset "Complex coherent states and displacement families" begin
    @algebra Boson begin
        @operator a
        @operator D(α) :unitary
        @adjoints D(α) => D(-α)
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
        @eigenfamily coherent(β ∈ ℂ) begin
            @normalized
            @eigen a => β
            @action D(α) => exp((α * conj(β) - conj(α) * β) * (1//2)) * coherent(α + β)
        end
        @identity coherent(0) == fock(0)
        @identity D(0) == I
        @products begin
            D(α) * D(β) => exp((α * conj(β) - conj(α) * β) * (1//2)) * D(α + β)
        end
    end

    @variables α::Complex β::Complex
    @test quantum_role(Boson.D(α)) === :operator
    @test quantum_role(Boson.coherent(β)) === :ket
    @test simplify(Boson.D(α) * Boson.fock(0)) == Boson.coherent(α)
    @test simplify(Boson.D(α) * Boson.coherent(0)) == Boson.coherent(α)
    @test simplify(Boson.coherent(0)) == Boson.fock(0)
    @test simplify(Boson.fock(0)' * Boson.coherent(0)) == 1
    @test simplify(Boson.coherent(0)' * Boson.fock(0)) == 1
    @test simplify(Boson.N * Boson.fock(3)) == 3 * Boson.fock(3)
    @test ket_vector(simplify(Boson.N * Boson.coherent(0))) == zero(Boson.space)
    @test simplify(Boson.a * Boson.coherent(β)) == β * Boson.coherent(β)
    @test simplify(Boson.D(1 + im)') == Boson.D(-1 - im)
    @test simplify(Boson.D(0)) == operator(identitymap(Boson.space))
    phase = cos(Num(1)) - im * sin(Num(1))
    @test simplify(Boson.D(1) * Boson.D(im)) == phase * Boson.D(1 + im)
    @test simplify(Boson.D(1) * Boson.D(2) * Boson.D(3)) == Boson.D(6)
    @test simplify(Boson.D(1) * Boson.coherent(im)) == phase * Boson.coherent(1 + im)
    @test simplify(Boson.D(1.0) * Boson.coherent(1.0im)) ==
          exp(-1.0im) * Boson.coherent(1.0 + 1.0im)

    q1, q2 = Boson(:coherent_q1), Boson(:coherent_q2)
    @test q1.D(1) != q2.D(1)
    @test q1.coherent(0) != q2.coherent(0)
    @test simplify(q1.D(α) * (q1.fock(0) * q2.fock(0))) ==
          q1.coherent(α) * q2.fock(0)
    @test_throws DimensionMismatch q1.D(1) * q2.fock(0)
    @test substitute(q1.D(α + β), Dict(α => 1 + im, β => 2 - im)) == q1.D(3)
    @test substitute(q1.coherent(α + β), Dict(α => 1 + im, β => 2 - im)) ==
          q1.coherent(3)
    @test substitute(q1.D(α), α => exp(im)).algebra === q1.D(0).algebra
    @test_throws ArgumentError substitute(q1.coherent(α), α => Inf)

    for expr in (q1.D(1 + im), q1.coherent(1 + im))
        latex = repr(MIME"text/latex"(), expr)
        @test startswith(latex, raw"$$") && endswith(latex, raw"$$")
        @test occursin(raw"coherent\_q1", latex)
        @test occursin(raw"\mathrm{i}", latex)
        @test !occursin("OperatorFamilyLabel", latex)
    end
    for expr in (q1.D(α), q1.coherent(α))
        latex = repr(MIME"text/latex"(), expr)
        @test occursin(raw"\alpha", latex) || occursin("α", latex)
        @test !occursin(r"real|imag", latex)
    end
    @test occursin("D(", repr(q1.D(1)))
    @test occursin("Operator families", repr(MIME"text/plain"(), q1))
    @test occursin("Identities", repr(MIME"text/plain"(), q1))
    @test_throws ArgumentError Boson.D(1, 2)
    @test_throws ArgumentError Boson.D(:not_a_scalar)
    @test_throws ArgumentError Boson.D(Inf)
    @test_throws ArgumentError Boson.coherent(Inf)
end

@testset "Operator declaration traits" begin
    @algebra TraitQubit HilbertSpace(:trait_qubit; dimension=2) begin
        @operator X :unitary :hermitian
        @operator H(t) :hermitian
        @operator C(t) :hermitian :unitary
        @operator W(t, τ) :unitary
        @basis z(n ∈ 0:1) begin
            @action X => z(1 - n)
        end
    end
    @test TraitQubit.X' == TraitQubit.X
    @test simplify(TraitQubit.X * TraitQubit.X * TraitQubit.z(0)) == TraitQubit.z(0)
    @test satisfies(generate_map(TraitQubit.X), Unitary())
    @test TraitQubit.H(1)' == TraitQubit.H(1)
    @test TraitQubit.C(im)' == TraitQubit.C(im)
    @test satisfies(generate_map(TraitQubit.C(im)), Unitary())
    @test quantum_role(TraitQubit.W(1, im)) === :operator
    @test TraitQubit.W(1, im) != TraitQubit.W(im, 1)
    @test_throws ArgumentError TraitQubit.W(1)
    invalid = :(@algebra Invalid begin
        @operator X :unknown_trait
    end)
    @test_throws ArgumentError macroexpand(@__MODULE__, invalid)
end

@testset "Parameterized adjoint and product rules" begin
    @algebra DisplacedWithoutProducts begin
        @operator D(α) :unitary
        @adjoints D(α) => D(-α)
    end
    @variables α::Complex
    D = DisplacedWithoutProducts.D(α)
    identity_operator = operator(identitymap(DisplacedWithoutProducts.space))
    @test simplify(D' * D) == identity_operator
    @test simplify(D * D') == identity_operator

    @algebra MatrixUnits begin
        @operator E(p, q)
        @products begin
            E(x, z) * E(z, y) => E(x, y)
        end
    end
    @test simplify(MatrixUnits.E(1, im) * MatrixUnits.E(im, 3)) == MatrixUnits.E(1, 3)
    mismatch = MatrixUnits.E(1, im) * MatrixUnits.E(2im, 3)
    @test simplify(mismatch) == mismatch
end
