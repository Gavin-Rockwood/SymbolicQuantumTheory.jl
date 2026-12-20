@testset "Sesquilinear pairing and ordered slots" begin
    F = ComplexField()
    H = InnerProductSpace(VectorSpace(:H, F), :standard)
    b = inner_product(H)
    v, w, u = (Point(H, name) for name in (:v, :w, :u))

    @test b == inner_product(H)
    @test hash(b) == hash(inner_product(H))
    @test domain(b) == H × H
    @test codomain(b) == F
    @test b.signature.spaces == (H, H)
    @test b.signature.field == F
    @test b.signature.conjugate_linear == (1,)
    @test b.signature.linear == (2,)
    @test !islinear(b, F)
    @test b(im * v, w) == -im * b(v, w)
    @test b(v, im * w) == im * b(v, w)
    diagonal = b(v, v)
    @test b(im * v, im * v) == diagonal
    @test belongs(diagonal, RealField())
    @test satisfies(diagonal, Nonnegative())
    @test b(v, w + u) == b(v, w) + b(v, u)
    @test inner_product(F)(im, 2) == -2im
    @test induced_norm(F)(3 + 4im) == 5
    @test induced_metric(F)(1, 1 + 2im) == 2
    R = RealField()
    real_pairing = inner_product(R)
    @test real_pairing.signature.linear == (1, 2)
    @test isempty(real_pairing.signature.conjugate_linear)
    @test real_pairing(-3, 4) == -12
    @test induced_metric(R)(2, -4) == 6

    X, Y = (VectorSpace(name, F) for name in (:X, :Y))
    P = InnerProductSpace(X × Y, :product)
    pairing = inner_product(P)
    x, x′, y, y′ = Point(X, :x), Point(X, :x′), Point(Y, :y), Point(Y, :y′)
    p, q = productpoint(P, x, y), productpoint(P, x′, y′)
    @test pairing.signature.spaces == (P, P)
    @test factors(domain(pairing)) == (X, Y, X, Y)
    @test pairing(p, q) == pairing((x, y), (x′, y′)) == pairing(x, y, x′, y′)
    @test pairing(im * p, q) == -im * pairing(p, q)
    @test pairing(p, im * q) == im * pairing(p, q)
    @test pairing(x, y, im * x′, im * y′) == im * pairing(p, q)
    @test pairing(x, y, im * x′, y′) != im * pairing(p, q)
end

@testset "Completeness refers to the selected induced metric" begin
    for F in (RealField(), ComplexField())
        H = InnerProductSpace(
            VectorSpace(:finite, F), :standard; properties=(FiniteDimensional(F, 2),),
        )
        @test satisfies(H, Hilbert())
        @test !hasprop(H, Hilbert())
        @test satisfies(H, Complete(induced_metric(H)))
        V = VectorSpace(:carrier, F; properties=(FiniteDimensional(F, 2),))
        @test satisfies(InnerProductSpace(V), Hilbert())
    end

    F = ComplexField()
    complete = InnerProductSpace(VectorSpace(:H∞, F), :standard; complete=true)
    @test satisfies(complete, Hilbert())
    @test !hasprop(complete, Hilbert())
    @test satisfies(complete, Complete(induced_metric(complete)))
    H = InnerProductSpace(VectorSpace(:open, F), :standard)
    metric = induced_metric(H)
    unrelated = Map(:unrelated_metric, domain(metric), codomain(metric))
    local_metric = Assumption(H, Complete(metric))
    local_unrelated = Assumption(H, Complete(unrelated))
    @test !satisfies(H, Hilbert())
    @test satisfies(H, Hilbert(), extend(Relations(), local_metric))
    @test !satisfies(H, Hilbert(), extend(Relations(), local_unrelated))
    @test !hasprop(H, Complete(metric))

    standard = InnerProductStructure(F, :standard)
    weighted = InnerProductStructure(F, :weighted)
    for choices in ((standard, weighted), (weighted, standard))
        V = Space(VectorSpace(:ambiguous, F), choices)
        @test_throws ArgumentError inner_product(V)
        @test inner_product(V, standard) != inner_product(V, weighted)
        @test induced_metric(V, standard) != induced_metric(V, weighted)
        R = extend(Relations(), Assumption(V, Complete(induced_metric(V, standard))))
        @test satisfies(V, Hilbert(standard), R)
        @test !satisfies(V, Hilbert(weighted), R)
    end
end
