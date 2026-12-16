@testset "shared algebra declarations" begin
    @test all(a -> a isa Algebra,
        (Algebra(), pauli_algebra(), boson_algebra(), canonical_algebra(), angular_momentum_algebra()))
    @test_throws ArgumentError Algebra(generators=(:a, :a))
    @test_throws ArgumentError Algebra(generators=(:a,), adjoints=(a=:b,))
    @test_throws ArgumentError Algebra(generators=(:a, :b), adjoints=(a=:b, b=:b))
    @test_throws ArgumentError Algebra(generators=(:a,), invertible_generators=(:b,))

    # A custom idempotent algebra uses the same product-rule path as built-ins.
    idempotent(a, b) = isequal(a, b) ? a : nothing
    custom = Algebra(generators=(:q,), adjoints=(q=:q,), product_rule=idempotent)
    H = HilbertSpace(:custom; algebra=custom)
    q = operators(H).q
    @test q' == q
    @test simplify(q*q) == q
    @test simplify(q^3) == q
    @test_throws ArgumentError eigenfamily(H, :missing)

    # A foreign space's active rules must not confer properties on these generators.
    K = HilbertSpace(:foreign; algebra=Algebra(generators=(:sx,), invertible_generators=(:sx,)))
    u = operators(K).sx
    @test u' != u
    @test u'' == u
    @test (u^2).op === :power
    @test inv(u).op === :power
    P = HilbertSpace(:spin; algebra=pauli_algebra())
    p = operators(P)
    @test p.sx^4 == identityoperator(P)
    @test p.sx^(-3) == p.sx
    @test simplify(q*q + identityoperator(H)) == q + identityoperator(H)
    @test simplify((u*u)*identityoperator(P)) != identityoperator((K,P))
    @test simplify((p.sx*p.sy)*q) == simplify((im*p.sz)*q)

    J = HilbertSpace(:fixed; algebra=angular_momentum_algebra(fixed_j=1))
    @test_throws ArgumentError ket(eigenfamily(J, :angular_momentum), 2, 0)
end

include("declarations_v2.jl")
