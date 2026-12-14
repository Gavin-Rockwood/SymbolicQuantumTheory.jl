@testset "explicit generator rewrite and oscillator family" begin
    H=HilbertSpace(:osc;algebra=oscillator_algebra())
    G=HilbertSpace(:unrelated;algebra=oscillator_algebra())
    a=operators(H)
    g=operators(G)
    T=GeneratorRewrite(H,(a.a=>a.x,a.x=>a.p))
    @test rewrite(a.a+a.x;transformation=T)==a.x+a.p
    @test rewrite((a.a+a.x)^2*g.n;transformation=T)==(a.x+a.p)^2*g.n
    @test rewrite(a.a*a.adag;transformation=T)==a.x*a.adag
    @test rewrite(a.a;transformation=compose(T,T))==a.p
    @test rewrite(g.x;transformation=T)==g.x
    Q=GeneratorRewrite(H,Tuple(o=>rewrite(o;basis=:quadrature) for o in values(a)))
    @test rewrite((a.a+a.n)^2;transformation=Q)==rewrite((a.a+a.n)^2;basis=:quadrature)
    @test_throws ArgumentError rewrite(a.a)
    @test_throws ArgumentError rewrite(a.a;transformation=T,basis=:quadrature)
    @test_throws ArgumentError rewrite(a.a;transformation=T,space=H)
    @test_throws ArgumentError GeneratorRewrite(H,(g.x=>a.x,))
    @test_throws ArgumentError GeneratorRewrite(H,(a.x=>g.x,))
    @test_throws ArgumentError compose(T,GeneratorRewrite(G,(g.x=>g.p,)))
    @test simplify(a.adag*fock_state(H,0))==fock_state(H,1)
    @test collapse_scalars(coherent_state(H,1)'*coherent_state(H,1))==1
    @test_throws ArgumentError position_state(H,1)
    C=ContinuousSpace(:line;algebra=configuration_algebra(hbar=3))
    c=operators(C)
    @test keys(c)==(:x,:p)
    @test expand(c.x*c.p-c.p*c.x)==3im*identityoperator(C)
    @test simplify(c.x*position_state(C,2))==2position_state(C,2)
    @test_throws ArgumentError coherent_state(C,1)
end

@testset "unitful one-pair oscillator bridge" begin
    @variables X
    B=ContinuousBase(:physical_line;dimension=1,domain=:real)
    chart=SmoothChart(B,:cartesian,(X,))
    C=chart_sections(configuration_model(B),chart;metric=reshape([1],1,1),density=1)
    H=HilbertSpace(:mode;algebra=oscillator_algebra())
    o=operators(H)
    T=OscillatorBridge(H,C;mass=2,frequency=2,hbar=1,units=:SI)
    ψ=section(C,1+X+X^2)
    a=rewrite(o.a;transformation=T)
    ad=rewrite(o.adag;transformation=T)
    residual=apply_map(a*ad-ad*a,ψ).expression-ψ.expression
    @test isapprox(Symbolics.value(Symbolics.substitute(residual,Dict(X=>0.7);fold=Val(true))),0;atol=1e-10)
    @test domain(a)==C.object
    @test codomain(ad)==C.object
    for original in (o.a,o.adag,o.x,o.p)
        roundtrip=rewrite(rewrite(original;transformation=T);transformation=inv(T))
        lhs=rewrite(roundtrip;basis=:ladder)
        rhs=rewrite(original;basis=:ladder)
        @test expand(lhs-rhs).op===:zero
    end
    n=rewrite(o.n;transformation=T)
    n_again=rewrite(rewrite(n;transformation=inv(T));transformation=T)
    dX=Symbolics.Differential(X)
    for polynomial in (1+X,X^2+X^3)
        f=section(C,polynomial)
        second=Symbolics.expand_derivatives(dX(dX(polynomial)))
        reference=((4X^2-1)*polynomial-second/4)/2
        for point in ((-0.3,),(0.5,),(1.2,))
            expected=point_value(section(C,reference),point)
            @test point_value(apply_map(n,f),point)≈expected
            @test point_value(apply_map(n_again,f),point)≈expected
        end
    end
    p=cartesian_momentum(C,1;hbar=1)
    x=coordinate_position(C,1)
    @test isequal(Symbolics.simplify(apply_map(x*p-p*x,ψ).expression-im*ψ.expression),0)
    @test_throws ArgumentError OscillatorBridge(H,C;mass=2,frequency=0,hbar=1,units=:SI)
    @test_throws ArgumentError OscillatorBridge(H,C;mass=2,frequency=2,hbar=1,units=:unspecified)
    @test_throws ArgumentError rewrite(fock_state(H,1);transformation=T)
    @test_throws ArgumentError rewrite(multiplication_operator(C,X^2);transformation=inv(T))
end
