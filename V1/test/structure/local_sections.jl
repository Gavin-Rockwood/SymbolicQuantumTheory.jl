@testset "local scalar section, ordered action and chart binders" begin
    @variables x q t
    B=ContinuousBase(:line;dimension=1)
    m=configuration_model(B)
    s=SmoothChart(B,:source,(x,))
    d=SmoothChart(B,:target,(q,))
    F=SmoothTransition(d,s,(2q,);inverse=(x/2,))
    c=chart_sections(m,s;metric=reshape([1],1,1),density=1)
    weighted=chart_sections(m,d;metric=reshape([4],1,1),density=2)
    flat=chart_sections(m,d;metric=reshape([4],1,1),density=1,measure_mode=:flat)
    U=ChartRewrite(c,weighted,F)
    W=ChartRewrite(c,flat,F)
    @test domain(U)==c && codomain(U)==weighted
    @test geometric_origin(m).base==B
    @test isequal(rewrite(x^2+t;transformation=U),4q^2+t)
    scalar(f)=Symbolics.simplify(Symbolics.expand(f))
    ψ=section(c,x^2+t)
    @test isequal(rewrite(ψ;transformation=U).expression,4q^2+t)
    @test isequal(scalar(rewrite(rewrite(ψ;transformation=U);transformation=inv(U)).expression),ψ.expression)
    @test isequal(scalar(rewrite(ψ;transformation=W).expression^2-2rewrite(ψ;transformation=U).expression^2),0)
    @test_throws ArgumentError rewrite(ψ;transformation=inv(U))
    @test_throws ArgumentError rewrite(q;transformation=U)
    @test_throws ArgumentError rewrite(section(c,x+q);transformation=U)
    M=multiplication_operator(c,x)
    D=coordinate_derivative(c,1)
    @test_throws ArgumentError rewrite(q*D;transformation=U)
    @test_throws ArgumentError rewrite(x*D;transformation=U)
    @test_throws ArgumentError apply_map(x*D,ψ)
    @test_throws ArgumentError rewrite(morphism(:unknown,c.object,c.object);transformation=U)
    @test_throws ArgumentError rewrite(exp(D);transformation=U)
    bad_power=SymbolicQuantumTheory.raw(:power,(D,-1),signature(D))
    @test_throws ArgumentError rewrite(bad_power;transformation=U)
    @test_throws ArgumentError apply_map(bad_power,ψ)
    @test_throws ArgumentError laplace_beltrami(flat)
    wrong_density=chart_sections(m,d;metric=reshape([4],1,1),density=3)
    @test_throws ArgumentError laplace_beltrami(wrong_density)
    @test_throws ArgumentError chart_sections(m,d;metric=reshape([-1],1,1),density=1)
    @test_throws ArgumentError chart_sections(m,d;metric=reshape([q],1,1),density=1)
    @test_throws ArgumentError ChartRewrite(c,weighted,inv(F))
    compact=chart_sections(m,d;metric=reshape([4],1,1),density=2,test_domain=:compact_support_inside_patch)
    @test_throws ArgumentError ChartRewrite(c,compact,F)
    wrong_metric=chart_sections(m,d;metric=reshape([1],1,1),density=2)
    @test_throws ArgumentError ChartRewrite(c,wrong_metric,F;metric_witness=:contradiction)
    @test point_value(section(c,sin(x)),(0.3,))≈sin(0.3)
    @test geometry_conditions(U) ⊆ geometry_conditions(rewrite(ψ;transformation=U))
    @test geometry_conditions(U) ⊆ geometry_conditions(rewrite(D;transformation=U))
    for A in (D*M,M*D,(D+M)^2),T in (U,W)
        left=apply_map(rewrite(A;transformation=T),rewrite(ψ;transformation=T)).expression
        right=rewrite(apply_map(A,ψ);transformation=T).expression
        @test isequal(scalar(left-right),0)
    end
    @test !isequal(scalar(apply_map(D*M-M*D,ψ).expression),0)
    @test isequal(scalar(apply_map(laplace_beltrami(weighted),rewrite(ψ;transformation=U)).expression),2)
    Iₓ=chart_integral(c,x^2+t)
    iₓ=chart_integral_parts(Iₓ)
    out=chart_integral_parts(rewrite(Iₓ;transformation=U))
    binder=only(out.coordinates)
    @test out.carrier==weighted
    @test out.density==2
    @test isequal(out.integrand,4binder^2+t)
    @test !isequal(only(iₓ.coordinates),binder)
    @test isequal(chart_integral_parts(rewrite(Iₓ;transformation=W)).density,2)
    @test_throws ArgumentError rewrite(chart_integral(c,x+q);transformation=U)
    @test_throws ArgumentError rewrite(bound_integral(Index(:k,ContinuousMeasure(:dk)),x);transformation=U)
    # alpha-rename if a substitution introduces an extant bound identity
    a=chart_integral_parts(substitute(Iₓ,Dict(t=>only(iₓ.coordinates))))
    @test !isequal(a.coordinates,iₓ.coordinates)
    @test isequal(a.integrand,only(a.coordinates)^2+only(iₓ.coordinates))
    nested=chart_integral(c,xo->chart_integral(c,xi->xo+2xi+t))
    outer=chart_integral_parts(rewrite(nested;transformation=U))
    inner=chart_integral_parts(outer.integrand)
    @test !isequal(outer.coordinates,inner.coordinates)
    @test isequal(inner.integrand,2only(outer.coordinates)+4only(inner.coordinates)+t)
    @test inner.density==outer.density==2
    @test isequal(scalar(rewrite(x^2+t;transformation=compose(inv(U),U))),x^2+t)
end

@testset "nonconstant Jacobian applied once per semantic action" begin
    @variables x q
    B=ContinuousBase(:half_line;dimension=1)
    m=configuration_model(B)
    s=SmoothChart(B,:positive_x,(x,);domain=ChartDomain(:positive_x,p->p[1]>0))
    d=SmoothChart(B,:positive_q,(q,);domain=ChartDomain(:positive_q,p->p[1]>0))
    F=SmoothTransition(d,s,(q^2,);inverse=(sqrt(x),),witness=ChartWitness(:positive_root;orientation=1))
    c=chart_sections(m,s;metric=reshape([1],1,1),density=1)
    flat=chart_sections(m,d;metric=reshape([4q^2],1,1),metric_positive=true,density=1,measure_mode=:flat)
    T=ChartRewrite(c,flat,F)
    ψ=section(c,x^3)
    moved=rewrite(ψ;transformation=T)
    D=coordinate_derivative(c,1)
    H=D*multiplication_operator(c,x)
    translated=apply_map(rewrite(H;transformation=T),moved)
    exact=rewrite(apply_map(H,ψ);transformation=T)
    fval(f,q0)=Symbolics.value(Symbolics.substitute(f,Dict(q=>q0);fold=Val(true)))
    for v in (0.5,1.2,3.0)
        @test fval(moved.expression,v)≈sqrt(2v)*v^6
        @test fval(translated.expression,v)≈fval(exact.expression,v)
        @test fval(abs2(moved.expression),v)≈2v*v^12
    end
    parts=chart_integral_parts(rewrite(chart_integral(c,x^2);transformation=T))
    u=only(parts.coordinates)
    @test isequal(parts.density,2u)
    @test isequal(parts.integrand,u^4)
    # Independent quadrature on closed subintervals inside both patches.
    function simpson(f,a,b;n=200)
        h=(b-a)/n
        h/3*(f(a)+f(b)+sum((isodd(j) ? 4 : 2)*f(a+j*h) for j in 1:n-1))
    end
    source_norm=simpson(v->abs2(point_value(ψ,(v,))),0.25,4.0)
    target_norm=simpson(v->abs2(point_value(moved,(v,))),0.5,2.0)
    @test source_norm≈target_norm rtol=1e-7
end
