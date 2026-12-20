import TermInterface

@testset "Tensor unit maps" begin
    F = ComplexField()
    V, W = VectorSpace(:V, F), VectorSpace(:W, F)
    x, y = Point(V, :x), Point(W, :y)
    u = Map(:u, Hom(F, F, V))
    A = Map(:A, Hom(F, W, W))
    b = Map(:b, Hom(F, W, F))
    a = identitymap(F)

    make = tensor_unit_map((:v => u, :w => A), (:w,), (:v, :w), F)
    product = indexed_tensor(:v => V, :w => W)
    @test domain(make) == W
    @test codomain(make) == product
    @test make(y) == indexed_tensor(:w => A(y), :v => u(1))
    @test make(2 * y) == 2 * make(y)
    @test make(y + Point(W, :z)) == make(y) + make(Point(W, :z))
    @test make == tensor_unit_map((:w => A, :v => u), (:w,), (:w, :v), F)
    @test hash(make) == hash(tensor_unit_map((:w => A, :v => u), (:w,), (:w, :v), F))
    @test TermInterface.maketerm(Map, TermInterface.operation(make),
                                TermInterface.arguments(make), nothing) == make
    @test tensor_factors(make) == (:v => u, :w => A)

    action = tensor_unit_map((:w => b, :v => identitymap(V)), (:w, :v), (:v,), F)
    @test action(indexed_tensor(:v => x, :w => y)) == b(y) * x
    rules = tensor_rules(product, :v => Algebra(), :w => Algebra(; actions=(b(y) => 1,)))
    @test evaluate(action, indexed_tensor(:v => x, :w => y), rules) == x
    partial_rules = tensor_rules(product, :v => Algebra(; actions=(u(1) => x,)),
                                 :w => Algebra(; actions=(A(y) => y,)))
    @test evaluate(make, y, partial_rules) == indexed_tensor(:v => x, :w => y)
    @test action(Point(product, :opaque)).method === evaluate

    prepare = tensor_unit_map((:v => u, :scalar => a), (), (:v,), F)
    @test domain(prepare) == F
    @test prepare(3) == 3 * u(1)
    B = Map(:B, Hom(F, V, V))
    @test (B ∘ prepare)(1) == B(u(1))
    @test prepare(0) == zero(V)
    @test tensor_unit_map((:v => u, :scalar => a), (:scalar,), (:v,), F)(3) == 3 * u(1)
    @test codomain(tensor_unit_map((:v => u, :scalar => a), (), (:v, :scalar), F)) ==
          indexed_tensor(:v => V, :scalar => F)
    @test tensor_unit_map((:scalar => a, :other => a), (), (), F)(3) == 3
    @test tensor_unit_map((:v => u, :w => A), (:v, :w), (:v, :w), F) ==
          indexed_tensor(:v => u, :w => A)

    @test tensor_unit_map((:w => A,), (:w,), (:w,), F) === A

    @test_throws DimensionMismatch tensor_unit_map((:v => u,), (), (), F)
    @test_throws ArgumentError tensor_unit_map((:v => u,), (:missing,), (:v,), F)
    @test_throws ArgumentError tensor_unit_map((:v => u,), (), (:v, :v), F)

    choose = Map(:choose, Maps(W, Hom(F, F, V)))
    guarded_ket = choose(Point(V, :unknown))
    held = tensor_unit_map((:v => guarded_ket, :scalar => a), (), (:v,), F)
    @test held(0).method === evaluate
    @test domain_conditions(held(0)) == domain_conditions(guarded_ket)

    unknown = Point(W, :unknown)
    pending = evaluate(make, Point(V, :unproven))
    @test !isempty(domain_conditions(pending))
    @test_throws ArgumentError evaluate(make, unknown,
        Relations(; assumptions=(Assumption(unknown, Not(Membership(W))),)))
end
