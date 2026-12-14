@testset "geometry, measures and finite sections" begin
    b=DiscreteBase(1:3);c=DiscreteBase(1:3)
    @test b!=c
    @test base_dimension(b)==0
    @test_throws ArgumentError DiscreteBase((1,1))
    @test_throws ArgumentError ContinuousBase(:x;dimension=2,domain=:real)
    f=BaseMap(b,c,(3,1,2));g=BaseMap(c,b,(2,3,1))
    @test domain(f)==b && codomain(f)==c
    @test apply_map(compose(g,f),1)==1
    @test compose(identitymap(c),f)===f
    @test compose(f,identitymap(b))===f
    @test_throws ArgumentError compose(f,f)
    @test_throws ArgumentError f'
    @test_throws ArgumentError BaseMap(b,c,(1,2,4))
    ctx=MapContext(:geo;linear=true,dagger=true,monoidal=true)
    B=Bundle(:B,b;fiber_model=FiberModel(1;pairing=:standard),triviality=:trivial,role=:wavefunction,context=ctx)
    C=Bundle(:C,c;fiber_model=FiberModel(2;pairing=:standard),triviality=:trivial,context=ctx)
    bf=BundleMap(B,C,f,([1;2;;],[2;3;;],[3;4;;]))
    @test apply_fiber(bf,1,2)==(point=3,value=(2,4))
    @test compose(identitymap(C),bf)===bf
    @test compose(bf,identitymap(B))===bf
    back=BundleMap(C,B,g,([1 0],[0 1],[1 1]))
    @test apply_fiber(compose(back,bf),1,2)==apply_fiber(back,3,(2,4))
    @test_throws ArgumentError compose(bf,bf)
    @test_throws ArgumentError BundleMap(B,C,identitymap(b),([1;2;;],))
    @test_throws ArgumentError bf'
    @test_throws ArgumentError fiber(B,4)
    μ=measure_on(b,CountingMeasure((3,1,2));weights=(3,1,2))
    @test μ.weights==(1,2,3)
    @test_throws ArgumentError measure_on(b,CountingMeasure((1,2)))
    @test_throws ArgumentError measure_on(b,CountingMeasure(1:3);weights=(1,0,1))
    @test_throws ArgumentError measure_on(b,ContinuousMeasure(:dx))
    @test_throws ArgumentError hilbert_sections(B;measure=measure_on(c,CountingMeasure(1:3)))
    m=hilbert_sections(B;measure=μ)
    @test m==hilbert_sections(B;measure=μ)
    @test hash(m)==hash(hilbert_sections(B;measure=μ))
    @test state_dimension(m)==3
    @test state_dimension(section_model(C))==6
    localspin=Bundle(:spin,b;dimension=2)
    @test state_dimension(TensorSpace(Tuple(fiber(localspin,i) for i in 1:3)))==8
    @test m.analytic.completion===:finite_complete
    s=section(m,(1,2,3));t=section(m,(2im,1,0))
    @test point_value(s,2)==(2,)
    @test section_innerproduct(s,s)==36
    @test section_innerproduct(t,s)==conj(section_innerproduct(s,t))
    @test_throws ArgumentError section(m,(1,2))
    @test_throws ArgumentError point_value(s,5)
    M=multiplication_operator(m,(2,3,4))
    @test point_value(apply_map(M,s),2)==(6,)
    rawK=[1 2 0;0 1 1;3 0 1]
    K=kernel_operator(m,rawK);rawK[1,1]=999
    @test section_operator_matrix(K,m)==[1 4 0;0 2 3;3 0 3]
    @test section_operator_matrix(K',m)≈[1 0 9;2 2 0;0 2 3]
    @test section_innerproduct(t,apply_map(K,s))≈section_innerproduct(apply_map(K',t),s)
    @test section_operator_matrix(K*M,m)==section_operator_matrix(K,m)*section_operator_matrix(M,m)
    @test section_operator_matrix(K+2M,m)==section_operator_matrix(K,m)+2section_operator_matrix(M,m)
    @test section_operator_matrix(K^2,m)==section_operator_matrix(K,m)^2
    @test apply_map(identitymap(m.object),s).values==s.values
    @test_throws ArgumentError apply_map(morphism(:unknown,m.object,m.object),s)
    @test_throws ArgumentError kernel_operator(m,zeros(2,2))
    mc=hilbert_sections(C;measure=measure_on(c,CountingMeasure(1:3)))
    R=kernel_operator(m,mc,ones(6,3));v=apply_map(R,s;target=mc)
    @test length(v.values)==3 && length(first(v.values))==2
    @test section_innerproduct(v,apply_map(R,s;target=mc))≈section_innerproduct(apply_map(R',v;target=m),s)
    line=configuration_line_model(:wave)
    @test base_dimension(line.geometry.base)==1
    @test fiber_rank(line.geometry)==1
    @test state_dimension(line)===:infinite
    @test line.analytic.operator_domain===:Schwartz
    @test line.analytic.completion===:declared
    @test_throws ArgumentError section(line,(1,))
    @test_throws ArgumentError point_value(line,0)
    @test_throws ArgumentError multiplication_operator(line,(1,))
    @test_throws ArgumentError fiber(line.geometry,1im)
    @test_throws ArgumentError hilbert_sections(line.geometry;measure=measure_on(line.geometry.base,ContinuousMeasure(:μ)))
    @test geometric_origin(abstract_hilbert_model(:abstract))===nothing
    @test_throws ArgumentError SpaceRepresentation(section_model(B))
end
@testset "spin and oscillator model adapters" begin
    m=point_hilbert_model(:spin;dimension=2)
    r=SpaceRepresentation(m;name=:spin,algebra=pauli_algebra())
    h=HilbertSpace(r);h2=HilbertSpace(r)
    @test h==h2
    @test space_model(h)==m
    @test geometric_origin(h).base isa PointBase
    @test operators(h)==operators(h2)
    ops=operators(h)
    F=AlgebraPresentation(:spin;generators=(:x,:y,:z),dagger=true,selfadjoint=(:x,:y,:z))
    X,Y,Z=values(algebra_generators(F))
    P=with_relations(F,(AlgebraRelation(X*Y,im*Z),AlgebraRelation(X^2,identitymap(F.object))))
    rep=OperatorRepresentation(P,h,(x=ops.sx,y=ops.sy,z=ops.sz))
    @test expand(represent(X*Y-im*Z,rep)).op===:zero
    @test_throws ArgumentError OperatorRepresentation(P,h,(x=ops.sx,y=ops.sx,z=ops.sz))
    @test collapse_scalars(tr(represent(X^2,rep)))==2
    w=configuration_line_model(:oscillator)
    rr=SpaceRepresentation(w;name=:oscillator,algebra=canonical_algebra())
    a=ContinuousSpace(rr);a2=ContinuousSpace(rr)
    @test operators(a)==operators(a2)
    @test position_state(a,0)==position_state(a2,0)
    @test space_model(a)==w
    @test any(c->c.kind===:canonical_units,geometry_conditions(a))
    @test geometric_origin(HilbertSpace(:abstract))===nothing
    @test_throws ArgumentError ContinuousSpace(r)
    @test geometry_conditions(operators(a).x*operators(a).p)==geometry_conditions(a)
    @test w!=hilbert_sections(w.geometry;measure=w.analytic.measure,operator_domain=:Schwartz)
end
