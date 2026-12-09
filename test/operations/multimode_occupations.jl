@testset "multimode function shifting" begin
    @variables ω K χ λ ν μ
    h1=ContinuousSpace(:multi_one);h2=ContinuousSpace(:multi_two)
    a=operators(h1);b=operators(h2); ns=(a.n,b.n); full=(h1,h2)
    F(f)=occupation_function(ns,f)
    eq(x,y)=normalform(x-y;space=full).op===:zero
    f=F((x,y)->1/(ω+K*x+χ*y))
    @test eq(a.a*f,F((x,y)->1/(ω+K*(x+1)+χ*y))*a.a)
    @test eq(b.adag*f,F((x,y)->1/(ω+K*x+χ*(y-1)))*b.adag)
    @test eq(f*a.a,a.a*F((x,y)->1/(ω+K*(x-1)+χ*y)))
    @test eq((a.adag*b.a)*f,F((x,y)->1/(ω+K*(x-1)+χ*(y+1)))*(a.adag*b.a))
    @test eq(f,occupation_function(reverse(ns),(y,x)->1/(ω+K*x+χ*y)))
    @test eq(f,occupation_function(ns,(ν,μ),1/(ω+K*ν+χ*μ)))
    @test eq(occupation_function(a.n,x->1/(ω+K*x))*b.n,F((x,y)->y/(ω+K*x)))
    @test eq(f*inv(f),identityoperator(full))
    joint=fock_state(h1,2)*fock_state(h2,3)
    @test simplify(F((x,y)->x*y)*joint)==6joint
    @test simplify(joint'*F((x,y)->x+y))==5joint'
    @test_throws SQT.SymbolicUtils.RuleRewriteError simplify(F((x,y)->1/(x-y-1))*(fock_state(h1,2)*fock_state(h2,1)))
    @test eq((a.a*f*b.adag)',b.a*f'*a.adag)
    @test eq(F((x,y)->(1+im)*x*y)',F((x,y)->(1-im)*x*y))
    @test eq(substitute(f,Dict(K=>0)),F((x,y)->1/(ω+χ*y)))
    @test eq(power_series(F((x,y)->1/(ω+λ*x*y));parameter=λ,order=2),F((x,y)->1/ω-λ*x*y/ω^2+λ^2*x^2*y^2/ω^3))
    @test eq(occupation_diagonal(a.adag*b.a+F((x,y)->x*y),ns),F((x,y)->x*y))
    @test signature(normalform(f*a.a))==signature(identityoperator(full))
    for k in -2:2,l in -2:2
        A=k<0 ? a.a^(-k) : a.adag^k
        B=l<0 ? b.a^(-l) : b.adag^l
        @test eq((A*f)*B,A*(f*B))
    end
    @test_throws ArgumentError occupation_function((a.n,a.n),(x,y)->x+y)
    @test_throws ArgumentError occupation_function((),()->1)
    @test_throws ArgumentError occupation_function(ns,(ν,ν),ν)
    @test_throws ArgumentError normalform(f*operator(:B,h1))
    @test !occursin("occupation",repr(f))
    @test !occursin("occupation",repr(MIME"text/latex"(),f))
    @test occursin("multi",repr(MIME"text/latex"(),f))
end
