@testset "declarative family labels and actions" begin
    h = HilbertSpace(:charge_space; algebra=Algebra(canonical_algebra();
        generators=(:charge, :jump), adjoints=(charge=:charge, jump=:jump)))
    g = HilbertSpace(:other_space)
    o = operators(h)
    shift = (ket, n) -> (ket(n + 1) + ket(n - 1)) / 2
    f = EigenFamily(o.charge; labels=Int, orthogonal=true,
        actions=(o.jump => (ket, n) -> (ket(n + 1) + ket(n - 1)) / 2,))
    @test simplify(o.charge * f(-2)) == -2f(-2)
    @test simplify(o.jump * f(0)) == shift(f, 0)
    @test simplify(f(0)' * o.jump) == shift(f, 0)'
    @test simplify(o.jump * f(0; normalized=false)) == o.jump * f(0; normalized=false)
    @test simplify(o.jump * f(0; degeneracy=1)) == o.jump * f(0; degeneracy=1)
    @test_throws ArgumentError f()
    @test_throws ArgumentError f(1, 2)
    @test_throws ArgumentError f(1.0)

    joint = EigenFamily(o.charge, o.x; labels=(Integer, Any),
        eigenvalues=((n, tag) -> n, (n, tag) -> 0),
        validator=ls -> last(ls) !== :excluded,
        actions=(o.jump => (ket, n, tag) -> ket(n + 1, tag),))
    @test simplify(o.jump * joint(Int32(0), :tag)) == joint(1, :tag)
    @test_throws ArgumentError joint(0.0, :tag)
    @test_throws ArgumentError joint(0, :excluded)
    @test_throws ArgumentError joint(0)

    bounded = EigenFamily(h, :bounded; labels=0:2:4,
        actions=(o.jump => (ket, n) -> n == 4 ? 0 : ket(n + 2),))
    @test simplify(o.jump * bounded(2)) == bounded(4)
    @test simplify(o.jump * bounded(4)) == zerooperator(signature(bounded(4)))
    @test_throws ArgumentError bounded(3)
    @test_throws ArgumentError bounded(6)

    composite = o.adag * o.a
    exact = EigenFamily(h, :exact; labels=Int,
        actions=(composite => (ket, n) -> ket(n + 1),
                 2o.jump => (ket, n) -> ket(n + 2)))
    @test simplify(composite) == o.n
    @test simplify(composite * exact(0)) == exact(1)
    @test simplify(composite^2 * exact(0)) == exact(2)
    @test simplify(2o.jump * exact(0)) == exact(2)
    @test simplify(o.n * exact(0)) == o.n * exact(0)

    fallback = (a, k) -> isequal(a, o.x) || isequal(a, o.jump) ? 2k : nothing
    mixed = EigenFamily(o.charge; labels=Int, action_hook=fallback,
        actions=(o.jump => (ket, n) -> n == 0 ? nothing : ket(0),))
    @test simplify(o.x * mixed(0)) == 2mixed(0)
    @test simplify(o.jump * mixed(0)) == 2mixed(0)
    @test simplify(o.jump * mixed(1)) == mixed(0)

    @test_throws ArgumentError EigenFamily(o.charge; labels=:integer)
    @test_throws ArgumentError EigenFamily(o.charge; labels=(Int, 2))
    @test_throws ArgumentError EigenFamily(o.charge; actions=o.jump => shift)
    @test_throws ArgumentError EigenFamily(o.charge; actions=(o.jump,))
    @test_throws ArgumentError EigenFamily(o.charge; actions=(o.jump => 2,))
    @test_throws ArgumentError EigenFamily(o.charge; actions=(o.jump => shift, o.jump => shift))
    @test_throws ArgumentError EigenFamily(o.charge; actions=(operator(:B, g) => shift,))
    @test_throws ArgumentError EigenFamily(o.charge; actions=(operator(:B; inputs=h, outputs=g) => shift,))
    @test_throws ArgumentError EigenFamily(o.charge; actions=(ket(:k, h) => shift,))
    wrong_arity = EigenFamily(o.charge; actions=(o.jump => identity,))
    @test_throws SymbolicQuantumTheory.SymbolicUtils.RuleRewriteError simplify(o.jump * wrong_arity(0))
    wrong_space = EigenFamily(o.charge; actions=(o.jump => (ket, n) -> SymbolicQuantumTheory.ket(:k, g),))
    @test_throws SymbolicQuantumTheory.SymbolicUtils.RuleRewriteError simplify(o.jump * wrong_space(0))
end

@testset "deferred family declarations resolve on their space" begin
    builder = EigenFamily(:charge; labels=Int, orthogonal=true,
        actions=(jump=(ket, n) -> ket(n + 1),))
    alg = Algebra(; generators=(:charge, :jump), adjoints=(charge=:charge,),
        families=(charge=builder,))
    h = HilbertSpace(:h; algebra=alg)
    g = HilbertSpace(:g; algebra=Algebra(alg; generators=(:offset,)))
    for space in (h, g)
        f = eigenfamilies(space).charge
        o = operators(space)
        @test f.space === space
        @test simplify(o.charge * f(3)) == 3f(3)
        shifted = simplify(o.jump * f(0))
        @test shifted == ket(space, :charge, 1)
        @test shifted.atom.data.family === f
        @test collapse_scalars(overlap(f(0), shifted)) == 0
        @test_throws ArgumentError f(1.0)
    end

    no_charge = HilbertSpace(:no_charge; algebra=Algebra(generators=(:jump,), families=(charge=builder,)))
    no_jump = HilbertSpace(:no_jump; algebra=Algebra(generators=(:charge,), families=(charge=builder,)))
    @test_throws ArgumentError eigenfamily(no_charge, :charge)
    @test_throws ArgumentError eigenfamily(no_jump, :charge)
    @test_throws ArgumentError EigenFamily(:charge; actions=(jump=2,))
    @test_throws ArgumentError EigenFamily(:charge; labels=:integer)
end
