@testset "Local smooth chart transitions" begin
    @variables x y z r θ φ t u v a b
    base=ContinuousBase(:relative;dimension=3)
    q=SmoothChart(base,:spherical,(r,θ,φ);domain=ChartDomain(:open_angles,
        p->p[1]>0 && 0<p[2]<oftype(float(p[2]),π) && abs(p[3])<oftype(float(p[3]),π)))
    c=SmoothChart(base,:cartesian,(x,y,z);domain=ChartDomain(:off_azimuth_cut,
        p->!iszero(p[2]) || p[1]>0))
    F=SmoothTransition(q,c,(x=>r*sin(θ)*cos(φ),y=>r*sin(θ)*sin(φ),z=>r*cos(θ));
        inverse=(r=>sqrt(x^2+y^2+z^2),θ=>atan(sqrt(x^2+y^2),z),φ=>atan(y,x)),
        witness=ChartWitness(:open_azimuth;orientation=1,determinant=r^2*sin(θ)))
    @test domain(F)==q && codomain(F)==c
    @test q.base==c.base==base
    @test q!=c
    @test q.coordinates==(r,θ,φ)
    @test any(g->g.kind===:conditional_chart_inverse,geometry_conditions(F))
    @test !any(g->g.kind===:conditional_chart_determinant,geometry_conditions(F))
    @test isequal(pullback(F,x+t),r*sin(θ)*cos(φ)+t)
    @test isequal(pullback(F,t),t)
    @test isequal(pullback(identitymap(c),x+y+t),x+y+t)
    @test_throws ArgumentError F'
    @test_throws ArgumentError compose(F,F)
    @test_throws ArgumentError metric_pullback(F,[1 0;0 1])
    @test isequal(metric_pullback(F,[1 0 0;0 1 0;0 0 1]),[1 0 0;0 r^2 0;0 0 r^2*sin(θ)^2])
    @test isequal(density_pullback(F),r^2*sin(θ))
    @test isequal(density_pullback(F,x),r^2*sin(θ)*pullback(F,x))
    for p in ((2.0,0.4,-2.7),(0.7,1.3,-0.8),(3.0,2.1,0.8),(1.0,2.3,2.7))
        xyz=apply_map(F,p)
        @test collect(xyz)≈[p[1]*sin(p[2])*cos(p[3]),p[1]*sin(p[2])*sin(p[3]),p[1]*cos(p[2])]
        @test collect(apply_map(inv(F),xyz))≈collect(p)
        @test collect(apply_map(compose(inv(F),F),p))≈collect(p)
        @test collect(apply_map(compose(F,inv(F)),xyz))≈collect(xyz)
        j=map(f->SymbolicQuantumTheory.chart_numeric(f,q.coordinates,p),jacobian(F))
        jinv=map(f->SymbolicQuantumTheory.chart_numeric(f,q.coordinates,p),inverse_jacobian(F))
        @test jinv*j≈[1 0 0;0 1 0;0 0 1]
    end
    for xyz in ((0,0,0),(0,0,1),(-1,0,1))
        @test_throws ArgumentError apply_map(inv(F),xyz)
    end
    for p in ((0,0.4,0.5),(1,0,0.5),(1,0.4,π),(1,Float64(π),0.5),(1,0.4,Float64(-π)),(1,0.4),(1,0.4,r))
        @test_throws ArgumentError apply_map(F,p)
    end
    @test_throws ArgumentError SmoothChart(base,:incorrect,(u,v))
    @test_throws ArgumentError SmoothChart(base,:duplicate,(x,x,z))
    @test_throws ArgumentError SmoothChart(base,:not_a_variable,(x+1,y,z))
    @test_throws ArgumentError SmoothTransition(q,c,F.images;inverse=F.inverse_images)
    other=SmoothChart(ContinuousBase(:relative;dimension=3),:cartesian,(x,y,z))
    @test_throws ArgumentError SmoothTransition(q,other,F.images;inverse=F.inverse_images)
    b2=ContinuousBase(:plane;dimension=2)
    C=SmoothChart(b2,:input,(u,v))
    D=SmoothChart(b2,:output,(a,b))
    reflection=SmoothTransition(C,D,(-u,v);inverse=(-a,b))
    @test reflection.orientation==-1
    @test apply_map(reflection,(2,3))==(-2,3)
    @test density_pullback(reflection)==1
    @test isequal(pullback(compose(inv(reflection),reflection),u+v),u+v)
    @test_throws ArgumentError SmoothTransition(C,D,(u,);inverse=(a,b))
    @test_throws ArgumentError SmoothTransition(C,D,(-u,v);inverse=(-a,b),
        witness=ChartWitness(:wrong_orientation;orientation=1))
    @test_throws ArgumentError SmoothTransition(C,D,(-u,v);inverse=(-a,b),
        witness=ChartWitness(:wrong_determinant;determinant=u))
    @test_throws ArgumentError SmoothTransition(C,D,(2u,v);inverse=(a,b),
        witness=ChartWitness(:wrong_inverse))
    @test_throws ArgumentError SmoothTransition(C,D,(u,u);inverse=(a,b),witness=ChartWitness(:singular))
    @test_throws ArgumentError SmoothTransition(C,D,(u+t,v);inverse=(a,b),witness=ChartWitness(:not_static))
    assigned=SmoothTransition(C,D,(b=>v+3,a=>2u);inverse=Dict(v=>b-3,u=>a/2))
    @test domain(assigned)==C && codomain(assigned)==D
    @test apply_map(assigned,(2,5))==(4,8)
    @test apply_map(inv(assigned),(4,8))==(2,5)
    @test isequal(pullback(assigned,a+2b+t),2u+2(v+3)+t)
    @test isequal(pullback(inv(assigned),u+v+t),a/2+b-3+t)
    @test jacobian(assigned)==[2 0;0 1]
    @test apply_map(SmoothTransition(C,D,[b=>v,a=>-u];inverse=(v=>b,u=>-a)),(2,3))==(-2,3)
    for bad in ((a=>u,), (a=>u,a=>v), (u=>u,b=>v), (a+1=>u,b=>v),
                (a=>u,v), (a=>u+t,b=>v), (a=>Inf,b=>v), (a=>im,b=>v), (a=>nothing,b=>v))
        @test_throws ArgumentError SmoothTransition(C,D,bad;inverse=(u=>a,v=>b))
    end
    for bad_inverse in ((u=>a,), (u=>a,u=>b), (a=>a,v=>b), (u=>a,b), (u=>a+t,v=>b))
        @test_throws ArgumentError SmoothTransition(C,D,(a=>u,b=>v);inverse=bad_inverse)
    end
    # A shared name is not permission to identify or compose patches.
    D2=SmoothChart(b2,:output,(a,b))
    reflection2=SmoothTransition(D2,C,(-a,b);inverse=(-u,v))
    @test_throws ArgumentError compose(reflection2,reflection)
    # Identical coordinate symbols on two charts still substitute simultaneously.
    swapped=SmoothChart(b2,:swapped,(u,v))
    exchange=SmoothTransition(C,swapped,(v,u);inverse=(v,u))
    @test isequal(pullback(exchange,u+2v),v+2u)
    assigned_exchange=SmoothTransition(C,swapped,(v=>u,u=>v);inverse=(v=>u,u=>v))
    @test isequal(pullback(assigned_exchange,u+2v+t),v+2u+t)
    line=ContinuousBase(:positive_line;dimension=1)
    positive=ChartDomain(:positive,p->only(p)>0)
    source=SmoothChart(line,:coordinate,(u,);domain=positive)
    target=SmoothChart(line,:squared_coordinate,(a,);domain=positive)
    squared=SmoothTransition(source,target,(u^2,);inverse=(sqrt(a),),witness=ChartWitness(:positive_square))
    @test squared.orientation===nothing
    @test isequal(density_pullback(squared),abs(2u))
    @test apply_map(inv(squared),apply_map(squared,(2,)))==(2.0,)
    @test_throws ArgumentError apply_map(squared,(-2,))
end
