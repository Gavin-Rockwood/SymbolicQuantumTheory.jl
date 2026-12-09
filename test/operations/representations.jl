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
