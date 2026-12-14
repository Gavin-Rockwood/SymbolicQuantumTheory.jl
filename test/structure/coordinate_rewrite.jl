@testset "coordinate assignments generate ordered operator substitutions" begin
    @variables x y u v τ
    Dx,Dy=differential_operators((x,y))
    Dv,Du=differential_operators((v,u))
    @test Dx==differential_operators((y,x))[2]
    @test hash(Dx)==hash(differential_operators((y,x))[2])
    @test isequal(apply_map(Dx,x^2+y),2x)
    @test apply_map(Dv,u^2+v)==1
    @test isequal(apply_map(identitymap(domain(Dx)),x+τ),x+τ)

    # Rule order is independent of generator tuple order.
    rules=(y=>v+τ,x=>u^2)
    C=CoordinateRewrite(rules;coordinates=(u,v),parameters=(τ,))
    @test isequal(rewrite(x+y;transformation=C),u^2+v+τ)
    @test isequal(rewrite(τ;transformation=C),τ)
    @test isequal(jacobian(C),[0 1;2u 0])
    @test isequal(density_pullback(C),abs(-2u))
    @test any(c->c.kind===:nonzero_coordinate_jacobian,geometry_conditions(C))
    @test_throws ArgumentError inv(C)
    @test apply_map(rewrite(Dy;transformation=C),v)==1
    @test isequal(Symbolics.simplify(apply_map(rewrite(Dx;transformation=C),u^4)),2u^2)

    X=multiplication_operator((y,x),x;name=:X)
    probe=u^4+v
    transported=rewrite(Dx*X;transformation=C)
    @test occursin("∂_u",repr(transported))
    @test occursin("X[",repr(transported))
    @test occursin("u",repr(transported))
    @test occursin("\\partial_{u}",repr(MIME"text/latex"(),transported))
    @test occursin("\\left[",repr(MIME"text/latex"(),transported))
    backwards_order=rewrite(X*Dx;transformation=C)
    residual=apply_map(transported,probe)-apply_map(backwards_order,probe)-probe
    @test isequal(Symbolics.simplify(Symbolics.expand(residual)),0)
    @test :nonzero_coordinate_jacobian in map(c->c.kind,geometry_conditions(transported))
    source_probe=x^2+y-τ
    expected=rewrite(apply_map(Dx*X+Dy^2,source_probe);transformation=C)
    moved=rewrite(source_probe;transformation=C)
    actual=apply_map(rewrite(Dx*X+Dy^2;transformation=C),moved)
    @test isequal(Symbolics.simplify(Symbolics.expand(actual-expected)),0)
    @test_throws ArgumentError apply_map(x*Dx,x)
    @test_throws ArgumentError rewrite(u*Dx;transformation=C)
    @test_throws ArgumentError rewrite(u;transformation=C)
    @test_throws ArgumentError rewrite(Du;transformation=C)
    @test_throws ArgumentError rewrite(exp(Dx);transformation=C)
    @test_throws ArgumentError rewrite(morphism(:unrealized,domain(Dx),domain(Dx));transformation=C)

    affine=CoordinateRewrite(Dict(y=>v+1,x=>2u);coordinates=(u,v),inverse=(v=>y-1,u=>x/2))
    @test isequal(rewrite(rewrite(x+y;transformation=affine);transformation=inv(affine)),x+y)
    @test isequal(apply_map(rewrite(Dx;transformation=compose(inv(affine),affine)),x^2),2x)
    @test isequal(metric_pullback(affine,[1 0;0 1]),[4 0;0 1])
    fixed_row_order=CoordinateRewrite(Dict(y=>v,x=>2u);original_coordinates=(x,y),coordinates=(u,v))
    @test isequal(metric_pullback(fixed_row_order,[3 0;0 7]),[12 0;0 7])
    @test isequal(density_pullback(affine,x),4u)
    @test_throws ArgumentError metric_pullback(affine,reshape([1],1,1))

    swap=CoordinateRewrite((y=>x,x=>y);coordinates=(x,y))
    @test isequal(rewrite(x+2y+τ;transformation=swap),y+2x+τ)
    @test isequal(apply_map(rewrite(Dx;transformation=swap),y^2),2y)
    inferred=CoordinateRewrite((x=>u+1,))
    @test isequal(rewrite(x;transformation=inferred),u+1)
    parameterized=CoordinateRewrite((x=>u+τ,);parameters=(τ,))
    @test isequal(rewrite(x;transformation=parameterized),u+τ)
    @test_throws ArgumentError CoordinateRewrite((x=>u+τ,))
    @test_throws ArgumentError CoordinateRewrite((x=>u+τ,);coordinates=(u,))
    @test_throws ArgumentError CoordinateRewrite((x=>u,);coordinates=(u,),parameters=(u,))
    @test_throws ArgumentError CoordinateRewrite((x=>u,);coordinates=(u,v))
    @test_throws ArgumentError CoordinateRewrite((x=>u,y=>u);coordinates=(u,v))
    @test_throws ArgumentError CoordinateRewrite((x=>u,x=>v);coordinates=(u,v))
    @test_throws ArgumentError CoordinateRewrite((x=>Inf,);coordinates=(u,))
    @test_throws ArgumentError CoordinateRewrite((x=>u^2,);inverse=(u=>sqrt(x),))
    branch=CoordinateRewrite((x=>u^2,);inverse=(u=>sqrt(x),),witness=ChartWitness(:positive;orientation=1))
    @test isequal(density_pullback(branch),2u)
    @test :conditional_chart_inverse in map(c->c.kind,geometry_conditions(branch))
end
