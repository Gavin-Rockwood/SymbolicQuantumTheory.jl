@testset "Normalized operator declarations and cancellations" begin
    C = ComplexField()
    H, K = (InnerProductSpace(VectorSpace(name, C), :standard;
                             properties=(FiniteDimensional(C, 2),)) for name in (:H, :K))
    U = Map(:U, Hom(H, K); properties=(Unitary(),))
    expanded = Map(:U, Hom(H, K); properties=(Coisometry(), Isometry(), Isometry()))
    @test U == expanded
    @test hash(U) == hash(expanded)
    @test length(Set((U, expanded))) == 1
    @test hasprop(U, Isometry())
    @test hasprop(U, Coisometry())
    @test !hasprop(U, Unitary())
    @test satisfies(U, Unitary())
    @test_throws ArgumentError Map(:invalid, H, K; properties=(Unitary(),))
    @test_throws ArgumentError Map(:invalid, Hom(H, K); properties=(OrthogonalProjection(),))
    @test Map(:U, Hom(H, K); properties=(Unitary(inner_product(H), inner_product(K)),)) == U
    @test simplify_operator(adjoint(U) ∘ U) == identitymap(H)
    @test simplify_operator(U ∘ adjoint(U)) == identitymap(K)
    R = Map(:R, End(H))
    @test simplify_operator((R ∘ adjoint(U)) ∘ U) == R
    @test simplify_operator(R ∘ (adjoint(U) ∘ U)) == R

    local_unitary = Map(:local_unitary, BoundedHom(H, K))
    local_product = adjoint(local_unitary) ∘ local_unitary
    scope = extend(Relations(), Assumption(local_unitary, Unitary()))
    @test simplify_operator(local_product) == local_product
    @test simplify_operator(local_product, scope) == identitymap(H)
    @test !satisfies(local_unitary, Unitary())
    @test !hasprop(local_unitary, Isometry())

    P = Map(:P, End(H); properties=(OrthogonalProjection(),))
    explicit_P = Map(:P, End(H); properties=(Idempotent(), SelfAdjoint(), Idempotent()))
    @test P == explicit_P
    @test hash(P) == hash(explicit_P)
    @test hasprop(P, Idempotent())
    @test hasprop(P, SelfAdjoint())
    @test !hasprop(P, OrthogonalProjection())
    @test satisfies(P, OrthogonalProjection())
    @test simplify_operator(adjoint(P)) == P
    @test simplify_operator(P ∘ P) == P
    @test simplify_operator(adjoint(P) ∘ P) == P

    H∞ = InnerProductSpace(VectorSpace(:H∞, C), :standard; complete=true)
    shift = Map(:S, End(H∞); properties=(Isometry(),))
    @test satisfies(shift, Isometry())
    @test !satisfies(shift, Coisometry())
    @test !satisfies(shift, Unitary())
    @test simplify_operator(adjoint(shift) ∘ shift) == identitymap(H∞)
    reverse_product = shift ∘ adjoint(shift)
    @test simplify_operator(reverse_product) == reverse_product
    infinite_projection = Map(:P∞, End(H∞); properties=(OrthogonalProjection(),))
    @test satisfies(infinite_projection, OrthogonalProjection())
    @test simplify_operator(adjoint(infinite_projection) ∘ infinite_projection) == infinite_projection

    Rfield = RealField()
    real_hilbert = InnerProductSpace(VectorSpace(:real, Rfield), :standard; complete=true)
    @test_throws ArgumentError Map(:invalid, End(real_hilbert); properties=(Unitary(),))

    half = Map(:half_identity, End(H); properties=(SelfAdjoint(), Positive()))
    @test satisfies(half, Positive())
    @test !satisfies(half, Idempotent())
    @test !satisfies(half, OrthogonalProjection())
    @test simplify_operator(half ∘ half) == half ∘ half

    half_identity = 0.5 * one(End(H))
    @test !satisfies(half_identity, OrthogonalProjection())
    @test simplify_operator(half_identity ∘ half_identity) != half_identity

    T = Map(:T, BoundedHom(H, K))
    positive_form = adjoint(T) ∘ T
    @test satisfies(positive_form, Positive())
    @test !satisfies(positive_form, OrthogonalProjection())

    Q = Map(:Q, End(H); properties=(OrthogonalProjection(),))
    @test !satisfies(Q ∘ P, OrthogonalProjection())
    @test !satisfies(Q ∘ P, Positive())
end

@testset "Positive expectations use the same pairing" begin
    C = ComplexField()
    p = InnerProductStructure(C, :standard)
    q = InnerProductStructure(C, :weighted)
    H = Space(VectorSpace(:H, C), (p, q); properties=(FiniteDimensional(C, 2),))
    A = Map(:A, End(H))
    v = Point(H, :v)
    yes = inner_product(H, p)(v, A(v))
    other = inner_product(H, q)(v, A(v))
    scope = extend(Relations(), Assumption(A, Positive(p)))

    @test satisfies(yes, Nonnegative(), scope)
    @test belongs(yes, RealField(), scope)
    @test !satisfies(yes, Nonnegative())
    @test !belongs(yes, RealField())
    @test !satisfies(other, Nonnegative(), scope)
    @test !belongs(other, RealField(), scope)
end
