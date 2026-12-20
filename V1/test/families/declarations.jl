@testset "independent state declarations" begin
    h = HilbertSpace(:h; algebra=canonical_algebra())
    g = HilbertSpace(:g)
    o = operators(h)
    F = EigenFamily(o.x; orthogonal=true)
    @test F.name === :x && F.space === h
    @test F(2; normalized=false, degeneracy=1) == ket(F, 2; normalized=false, degeneracy=1)
    @test F(2) != EigenFamily(o.x)(2)
    @test collapse_scalars(overlap(F(1), F(2))) == 0
    @test_throws ArgumentError F()
    @test_throws ArgumentError F(1, 2)
    @test_throws ArgumentError EigenFamily(IDENTITY)
    @test_throws ArgumentError EigenFamily(ket(:k, h))
    @test_throws ArgumentError EigenFamily(operator(:A; inputs=h, outputs=g))
    @test_throws ArgumentError EigenFamily(o.x, operator(:A,g); eigenvalues=(identity,identity))
    @test_throws ArgumentError EigenFamily(o.x, o.p)
    @test_throws ArgumentError EigenFamily(o.x; eigenvalue=identity, eigenvalues=(identity,))
    T = EigenFamily(o.x * operator(:A, g))
    @test T.space == TensorSpace((h,g))
    A, B = operator(:A,h), operator(:B,h)
    joint = EigenFamily(A, B; eigenvalues=((i,j)->i+j, (i,j)->i-j))
    @test simplify(A*joint(3,2)) == 5joint(3,2)
    @test simplify(B*joint(3,2)) == joint(3,2)
    @variables n ε
    @test substitute(F(n), Dict(n=>2)) == F(2)
    for H in (A+B, A*B, 2A, o.p*o.x, o.a*o.adag, A^2)
        energy = EigenFamily(H; eigenvalue=i -> i+1)
        k = energy(2)
        @test simplify(H*k) == 3k
        @test simplify(k'*H') == 3k'
        @test simplify(H^2*k) == 9k
        @test simplify(exp(H)*k) == exp(3)*k
        @test repr(k) == "|2⟩"
    end
    ψ = ket(:ψ, h; eigenvalues=(A=>ε, B=>2))
    @test simplify(A*ψ) == ε*ψ
    @test simplify(B*ψ) == 2ψ
    χ = substitute(ψ, Dict(ε=>4))
    @test simplify(A*χ) == 4χ
    @test repr(χ) == repr(ket(:ψ,h))
    @test repr(MIME"text/latex"(),χ) == repr(MIME"text/latex"(),ket(:ψ,h))
    b = bra(:b, h; eigenvalues=(A=>im,))
    @test simplify(b*A') == -im*b
    @test_throws ArgumentError ket(:ψ,h; eigenvalues=(A=>1,A=>2))
    @test_throws ArgumentError ket(:ψ,g; eigenvalues=(A=>1,))
end

@testset "inherited algebra and named families" begin
    base = canonical_algebra()
    extra(a,b) = a.atom.name === :q && a == b ? a : nothing
    child = Algebra(base; generators=(:q,), adjoints=(q=:q,), product_rule=extra,
        families=(charge=h -> EigenFamily(operators(h).q),), parameters=(α=1,))
    ext = Algebra(child; generators=(:r,), parameters=(β=2,))
    h = HilbertSpace(:h; algebra=ext)
    g = HilbertSpace(:h; algebra=ext)
    o = operators(h)
    @test ext.parameters == (α=1,β=2)
    @test :q ∉ base.generators
    @test simplify(o.q*o.q) == o.q
    @test simplify(o.adag*o.a) == o.n
    @test simplify(o.p*o.x) == o.x*o.p-im*identityoperator(h)
    @test simplify(o.q*operators(g).q) != o.q
    @test length(simplify_rules(ext.rules)) == 2
    f = eigenfamilies(h)
    @test keys(f) == (:number,:coherent,:position,:momentum,:charge)
    @test f.number(3) == ket(h,:number,3) == fock_state(h,3)
    @test f.charge(3)' == bra(h,:charge,3)
    @test hash(f.charge(3)) == hash(ket(h,:charge,3))
    @test f.charge(3) != ket(g,:charge,3)
    @test simplify(o.q*f.charge(3)) == 3f.charge(3)
    @test simplify(o.a*f.number(1)) == f.number(0)
    @test_throws ArgumentError Algebra(ext; generators=(:x,))
    @test_throws ArgumentError Algebra(ext; adjoints=(a=:a,))
    override = Algebra(ext; families=(charge=h -> EigenFamily(operators(h).r),))
    s = HilbertSpace(:s; algebra=override)
    @test eigenfamily(s,:charge).observables == (operators(s).r,)
    for invalid in (h -> 1, h -> EigenFamily(o.q), 1)
        bad = HilbertSpace(:bad; algebra=Algebra(families=(bad=invalid,)))
        @test_throws ArgumentError eigenfamily(bad,:bad)
    end
    legacy = Algebra(family_factory=(h,name) -> EigenFamily(h,name))
    layer = Algebra(legacy; family_factory=(h,name) -> nothing)
    @test eigenfamily(HilbertSpace(:s; algebra=layer), :custom).name == :custom
end

include("../../examples/transmon_families.jl")

@testset "child product precedence across mixed spaces" begin
    base = Algebra(generators=(:u,:v), product_rule=(a,b) -> a)
    child = Algebra(base; generators=(:w,),
                    product_rule=(a,b) -> a.atom.name === :u ? b : nothing)
    h = HilbertSpace(:parent; algebra=base)
    g = HilbertSpace(:child; algebra=child)
    p, c = operators(h), operators(g)
    @test simplify((p.u*p.v)*(c.u*c.v)) == simplify(p.u*c.v)
    @test simplify(c.v*c.u) == c.v
    @test simplify(c.w*c.u) == c.w*c.u
    @test simplify(c.v*c.w) == c.v*c.w
    @test simplify(c.u*p.u) == simplify(p.u*c.u)
end

include("eigenfamily_macro.jl")
