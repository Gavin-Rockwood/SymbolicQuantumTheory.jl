@testset "canonical spaces and conversion" begin
 H=ContinuousSpace(:oscillator); o=operators(H); I=identityoperator(H)
 @test H!=ContinuousSpace(:oscillator)
 @test operators(H)==o
 @test all(g->signature(g)==Signature(H,H),values(o))
 @test o.a'==o.adag
 @test all(g->g'==g,(o.n,o.x,o.p))
 @test simplify(o.a*o.adag-o.adag*o.a)==I
 @test simplify(o.x*o.p-o.p*o.x)==im*I
 @test simplify(o.n*o.x-o.x*o.n)==-im*o.p
 @test simplify(o.n*o.p-o.p*o.n)==im*o.x
 @test simplify(to_ladder(o.x*o.p-o.p*o.x;expand=true))==im*I
 @test simplify(to_quadrature(o.adag*o.a;expand=true)-to_quadrature(o.n;expand=true))==zerooperator(H)
 @test to_ladder(o.n)==o.adag*o.a
 @test simplify(to_ladder(to_quadrature(o.a);expand=true))==o.a
 @test simplify(to_quadrature(to_ladder(o.x);expand=true))==o.x
 @test simplify(to_ladder(to_quadrature(o.n);expand=true))==o.n
 @test to_ladder(operator(:x,H)).atom.name===:x
 @test to_ladder(o.x).args[1] isa Symbolics.Num
 @test isequal(Symbolics.simplify(to_ladder(o.x).args[1]^2),1//2)
 @test signature(o.a*operators(ContinuousSpace(:other)).a).left |> length == 2
 # Expansion distributes sums without unrolling repeated factors in each term.
 x,p = operator(:X,H),operator(:P,H)
 @test x*x == x^2
 @test (x*x)*x == x^3
 @test x*(x*x) == x^3
 @test x^2*x^3 == x^5
 @test (x*p)*p == x*p^2
 @test x*(x*p) == x^2*p
 @test (p*x)*(x*p) == p*(x^2*p)
 @test x*p != p*x
 @test to_quadrature((x+p)^2;expand=true) == x^2+x*p+p*x+p^2
 @test to_quadrature((x+p)^3;expand=true) ==
     x^3+x^2*p+(x*p)*x+(x*p)*p+(p*x)*x+(p*x)*p+p^2*x+p^3
 @test to_quadrature(x^2;expand=true) == x^2
 @test to_quadrature((2*x+p)^2;expand=true) == 4*x^2+2*(x*p)+2*(p*x)+p^2
 @test to_quadrature(to_quadrature((x+p)^2;expand=true);expand=true) ==
     to_quadrature((x+p)^2;expand=true)
end

@testset "operator-basis rewrite" begin
 H=ContinuousSpace(:rewrite);o=operators(H);I=identityoperator(H)
 other=ContinuousSpace(:rewrite);p=operators(other)
 @variables rewrite_ω
 @test expand(rewrite(rewrite_ω*(o.n+1//2);basis=:quadrature)-(rewrite_ω/2)*(o.x^2+o.p^2)).op===:zero
 @test expand(rewrite(o.x*o.p-o.p*o.x;basis=:ladder))==im*I
 @test rewrite(o.n;basis=:ladder)==o.adag*o.a
 @test rewrite(o.a*o.adag;basis=:ladder)==o.a*o.adag
 @test expand(rewrite(rewrite(o.a;basis=:quadrature);basis=:ladder))==o.a
 @test expand(rewrite(rewrite(o.x;basis=:ladder);basis=:quadrature))==o.x
 @test rewrite((o.x+o.p)^2;basis=:ladder)==to_ladder((o.x+o.p)^2)
 @test rewrite(o.n*p.n;basis=:ladder,space=H)==(o.adag*o.a)*p.n
 @test rewrite(p.n;basis=:ladder,space=H)==p.n
 @test signature(rewrite(o.n*p.n;basis=:quadrature,space=H))==signature(o.n*p.n)
 named_x=operator(:x,H)
 @test rewrite(named_x;basis=:quadrature)==named_x
 @test rewrite(3;basis=:ladder)==3
 @test_throws ArgumentError rewrite(o.x;basis=:unknown)
 @test_throws ArgumentError rewrite(o.x;basis=:ladder,space=:rewrite)
 A,B=operator(:A,H),operator(:B,H)
 @test rewrite((A+B)^2;basis=:ladder)==(A+B)^2
 @test rewrite(rewrite(o.n^2+o.x;basis=:ladder);basis=:ladder)==rewrite(o.n^2+o.x;basis=:ladder)
end

@testset "basis definitions retain their prefactors" begin
 H=ContinuousSpace(:prefactors);o=operators(H);I=identityoperator(H)
 expected=(o.x^2+o.p^2-I)/2
 result=rewrite(o.n;basis=:quadrature)
 @test result==expected
 @test result.op===:scale && result.args[1]==1//2
 @test rewrite(result;basis=:quadrature)==result
 @test expand(rewrite(result-o.n;basis=:ladder)).op===:zero
 @test rewrite(3o.n;basis=:quadrature)==3expected
 @test expand(rewrite(-o.n;basis=:quadrature)+expected).op===:zero
 @test rewrite(o.n;basis=:quadrature)==expected
 # Historical aliases still distribute their coefficients when requested.
 @test to_quadrature(o.n;expand=true).op===:add
end

@testset "single-pass substitution and constructor rebuilding" begin
 H=ContinuousSpace(:one_pass);o=operators(H)
 A,B,C,D=(operator(n,H) for n in (:A,:B,:C,:D))
 @test substitute(A+B,Dict(A=>B,B=>C))==B+C
 @test substitute(A*B,Dict(A=>C,C*B=>D))==C*B
 @test substitute(A*B,Dict(A*B=>D,A=>C))==D
 @test substitute(A,Dict(A=>A+B,B=>C))==A+B
 @test substitute(A*B,Dict(A=>B))==B^2
 @test substitute(A+B,Dict(A=>B))==2B
 @test substitute(A^2,Dict(A=>B+C))==(B+C)^2
 @test substitute(A*B,Dict(A=>B+C))==(B+C)*B
 @test substitute(o.a*o.adag,Dict())==o.a*o.adag
 @test rewrite((o.x+o.p)^2;basis=:ladder)==(rewrite(o.x;basis=:ladder)+rewrite(o.p;basis=:ladder))^2
 @test rewrite(2A+2B;basis=:quadrature)==2A+2B
 @test rewrite(2A+2B;basis=:quadrature).op===:add
 @test rewrite(o.a*o.adag;basis=:ladder)!=expand(o.a*o.adag)
 @test_throws MethodError rewrite(o.n;basis=:quadrature,expand=true)
 @variables pass_x pass_y
 @test isequal(substitute(pass_x+pass_y,Dict(pass_x=>pass_y,pass_y=>1)),pass_y+1)
 # A callback can replace a by b and b by c, without revisiting the inserted b.
 function chained_basis(node,target)
     ops=operators(node.atom.data.space)
     node.atom.name===:a && return ops.b
     node.atom.name===:b && return ops.c
     nothing
 end
 custom=HilbertSpace(:chained;algebra=Algebra(generators=(:a,:b,:c),representation=chained_basis))
 cs=operators(custom)
 @test rewrite(cs.a+cs.b;basis=:ladder)==cs.b+cs.c
 ctx=MapContext(:replacement;linear=true,dagger=true)
 obj=MapObject(ctx,:object);other=MapObject(ctx,:other)
 X,Y,Z=(morphism(n,obj,obj) for n in (:X,:Y,:Z))
 @test substitute(X+Y,Dict(X=>Y,Y=>Z))==Y+Z
 @test substitute(X*Y,Dict(X=>Y))==Y*Y
 @test substitute(X^2,Dict(X=>Y+Z))==(Y+Z)^2
 @test_throws ArgumentError substitute(X,Dict(X=>morphism(:bad,other,other)))
 @test_throws ArgumentError substitute(pass_x*X,Dict(pass_x=>Y))
end
@testset "algebra-declared operator bases" begin
    function convert_grid(g,target)
        o=operators(g.atom.data.space)
        target===:grid || error("unsupported target reached the callback")
        g==o.x && return o.y
        g==o.y && return o.z
        nothing
    end
    H=HilbertSpace(:basis;algebra=Algebra(generators=(:x,:y,:z),
        representation=convert_grid,basis_targets=(:grid,)))
    # Same printed name is not the same selection.
    K=HilbertSpace(:basis;algebra=Algebra(generators=(:x,)))
    o=operators(H); p=operators(K)
    @test rewrite(o.x;basis=:grid)==o.y  # no revisit of inserted y
    @test rewrite(o.y;basis=:grid)==o.z
    @test rewrite(o.z;basis=:grid)==o.z
    @test rewrite(o.x*p.x;basis=:grid)==o.y*p.x
    @test rewrite(o.x*p.x;basis=:grid,space=H)==o.y*p.x
    @test rewrite(p.x;basis=:grid,space=H)==p.x
    @test rewrite(2;basis=:grid,space=H)==2
    @test rewrite(o.x;basis=:ladder)==o.x
    @test rewrite(2;basis=:ladder)==2
    @test_throws ArgumentError rewrite(o.x;basis="grid")
    @test_throws ArgumentError rewrite(o.x;basis=:grid,space=:basis)
    @test_throws ArgumentError rewrite(o.x;basis=:missing)
    @test_throws ArgumentError rewrite(o.x*p.x;basis=:grid,space=K)
    @test_throws ArgumentError rewrite(p.x;basis=:grid)
    @test_throws ArgumentError rewrite(2;basis=:grid)
    @test_throws ArgumentError Algebra(basis_targets=[:grid])
    @test_throws ArgumentError Algebra(basis_targets=(:grid,:grid))

    legacy=HilbertSpace(:legacy_basis;algebra=Algebra(generators=(:x,),
        representation=(g,target)->target===:ladder ? identityoperator(g.atom.data.space) : nothing))
    @test rewrite(operators(legacy).x;basis=:ladder)==identityoperator(legacy)
    osc=ContinuousSpace(:mixed_basis_osc); c=operators(osc)
    @test rewrite(o.x*c.a;basis=:grid)==o.y*c.a
    @test rewrite(c.x;basis=:ladder)==to_ladder(c.x)

    wrong=HilbertSpace(:wrong_basis;algebra=Algebra(generators=(:x,),
        representation=(g,target)->p.x,basis_targets=(:grid,)))
    @test_throws ArgumentError rewrite(operators(wrong).x;basis=:grid)
end
