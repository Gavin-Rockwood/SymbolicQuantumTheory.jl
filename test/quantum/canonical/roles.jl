@testset "Normalization and concrete rank-one projections" begin
    F = ComplexField()
    H = InnerProductSpace(VectorSpace(:H, F), :standard;
                          properties=(FiniteDimensional(F, 2),))
    ψ = ket(:ψ, H; properties=(Normalized(),))
    explicitly_isometric = ket(:ψ, H; properties=(Isometry(),))
    U = operator(:U, H; properties=(Unitary(),))
    @test ψ == explicitly_isometric
    primitive = Map(:ψ, Kets(H); properties=(Normalized(),))
    primitive_isometry = Map(:ψ, Kets(H); properties=(Isometry(),))
    @test primitive == primitive_isometry
    @test hash(primitive) == hash(primitive_isometry)
    @test_throws ArgumentError Map(:invalid, Operators(H); properties=(Normalized(),))
    @test_throws ArgumentError Map(:invalid, Bras(H); properties=(Normalized(),))
    @test hash(ψ) == hash(explicitly_isometric)
    @test hasprop(interpret_map(ψ), Isometry())
    @test !hasprop(interpret_map(ψ), Normalized())
    @test satisfies(interpret_map(ψ), Normalized())
    @test quantum_role(U * ψ) === :ket
    @test satisfies(interpret_map(U * ψ), Normalized())
    @test quantum_role(adjoint(ψ)) === :bra
    @test quantum_role(adjoint(adjoint(ψ))) === :ket
    @test quantum_role(adjoint(U)) === :operator

    @test_throws ArgumentError basis_vector(H, 0)
    @test_throws ArgumentError basis_vector(H, 3)
    e₁, e₂ = basis_vector(H, 1), basis_vector(H, 2)
    k₁ = ket(e₁; properties=(Normalized(),))
    projection = k₁ * adjoint(k₁)
    @test quantum_role(projection) === :operator
    @test satisfies(interpret_map(projection), OrthogonalProjection())
    @test evaluate(projection, e₂) == zero(H)
    @test interpret_map(projection)(e₂) == zero(H)
    @test evaluate(projection, e₁) == e₁
    @test quantum_role(adjoint(k₁) * k₁) === :scalar
    @test interpret(adjoint(k₁) * k₁) == 1
end

@testset "Continuity and restricted scalar-to-system actions" begin
    C = ComplexField()
    H = InnerProductSpace(VectorSpace(:H∞, C), :standard; complete=true)
    ψ = ket(:ψ, H)
    A = operator(:A, H)
    b = bra(:b, H)

    @test !isbounded(interpret_map(A))
    @test quantum_role(A * ψ) === :ket
    @test belongs(interpret_map(A * ψ), Kets(H))
    @test quantum_role(b * A) === :functional
    @test !belongs(interpret_map(b * A), Bras(H))

    evidenced = operator(Map(:bounded, BoundedHom(H, H)))
    @test !hasprop(interpret_map(evidenced), Bounded())
    @test quantum_role(b * evidenced) === :bra
    @test belongs(interpret_map(b * evidenced), Bras(H))

    scope = extend(Relations(), Assumption(interpret_map(A), Bounded(2)))
    @test quantum_role(b * A, scope) === :bra
    @test belongs(interpret_map(b * A, scope), Bras(H), scope)
    @test quantum_role(b * A) === :functional
    @test !hasprop(interpret_map(A), Bounded(2))

    D = dense_domain(H, VectorSpace(:core, C))
    restricted = operator(Map(:restricted, Hom(D, H)))
    application = restricted * ψ
    input = ket_vector(ψ)
    condition = Assumption(input, Membership(D))
    @test condition in domain_conditions(interpret_map(application))
    admitted = extend(Relations(), condition)
    @test !(condition in domain_conditions(interpret_map(application, admitted), admitted))
    @test condition in domain_conditions(interpret_map(application))
    denied = extend(Relations(), Assumption(input, Not(Membership(D))))
    @test_throws ArgumentError interpret_map(application, denied)
end
