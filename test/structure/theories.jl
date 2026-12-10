using Symbolics: @variables
@testset "theory records, algebraic states and lattices" begin
    p=AlgebraPresentation(:state;generators=(:x,),dagger=true,selfadjoint=(:x,))
    x=p.generators.x
    r=MatrixRepresentation(p,(x=[0 1;1 0],))
    s=AlgebraicState(r,[1 0;0 0])
    @test state_value(s,identitymap(p.object))==1
    @test state_value(s,x)==0
    @test state_value(s,(identitymap(p.object)+x)'*(identitymap(p.object)+x))==2
    @test normalform(x*x-identitymap(p.object)).op!==:zero
    @test_throws ArgumentError AlgebraicState(r,[2 0;0 -1])
    @test_throws ArgumentError AlgebraicState(r,[1 0;0 1])
    t=QuantumTheory(:abstract;algebra=p)
    @test t.geometry===nothing
    @test t.state_model===nothing
    @test QuantumTheory(:represented;representation=r).algebra===p
    h=finite_hilbert_model(:spin,2)
    @test QuantumTheory(:spin;representation=r,state_model=h).state_model==h
    @test_throws ArgumentError QuantumTheory(:bad;representation=r,state_model=finite_hilbert_model(:wrong,3))
    config=DiscreteBase((:a,:b));time=DiscreteBase((0,1))
    @test QuantumTheory(:mechanics;role=:mechanics,geometry=config,history_base=time).history_base==time
    @test_throws ArgumentError QuantumTheory(:bad;role=:mechanics,geometry=config,history_base=config)
    bundle=Bundle(:wavefunction,config;fiber_model=FiberModel(1;pairing=:standard),triviality=:trivial)
    waves=hilbert_sections(bundle;measure=measure_on(config,CountingMeasure((:a,:b))))
    @test QuantumTheory(:mechanics;role=:mechanics,state_model=waves,history_base=time).state_model==waves
    @test_throws ArgumentError QuantumTheory(:bad;role=:mechanics,state_model=waves,history_base=config)
    @test_throws ArgumentError QuantumTheory(:bad;role=:unknown)
    chain=lattice_theory(:chain,DiscreteBase((:a,:b,:c)),h)
    @test chain.state_model.dimension==8
    @test site_model(chain,:a)!=site_model(chain,:b)
    a=lattice_operator(chain,:a,[0 1;1 0]);b=lattice_operator(chain,:b,[1 0;0 -1])
    z=lattice_operator(chain,:a,[1 0;0 -1])
    @test normalform(commutator(a,b);space=chain.state_model).op===:zero
    @test normalform(commutator(a,z);space=chain.state_model).op!==:zero
    @test_throws ArgumentError site_model(chain,:missing)
end
@testset "checked transport between fixed finite fibers" begin
    @variables t
    a=finite_hilbert_model(:reference,2);b=occurrence(a;name=:moving)
    e11=matrix_unit(a,b,1,1);e22=matrix_unit(a,b,2,2)
    e12=matrix_unit(a,b,1,2);e21=matrix_unit(a,b,2,1)
    u=((1-t^2)*(e11+e22)+2t*(e21-e12))/(1+t^2)
    f=FiberTransport(a,b,u,u';unitary=true)
    @test domain(f)==a
    @test codomain(f)==b
    z=finite_map(:Z,b,b,[1 0;0 -1]);ref=pullback(z,f)
    connection=transport_connection(f,t)
    @test normalform(differentiate(ref,t)-commutator(ref,connection;space=a);space=a).op===:zero
    @test normalform(transport(ref,f)-z;space=b).op===:zero
    @test normalform(compose(FiberTransport(b,a,u',u;unitary=true),f).forward-identitymap(a);space=a).op===:zero
    @test_throws ArgumentError FiberTransport(a,b,u,2u')
    @test_throws ArgumentError FiberTransport(a,b,u,u)
    @test_throws ArgumentError transport(z,f)
end
@testset "isotony and independently declared locality" begin
    pa=AlgebraPresentation(:a;generators=(:a,));pb=AlgebraPresentation(:b;generators=(:b,))
    pab=AlgebraPresentation(:ab;generators=(:a,:b));pabc=AlgebraPresentation(:abc;generators=(:a,:b,:c))
    a=ObservableRegion(:a,(:a,),pa);b=ObservableRegion(:b,(:b,),pb)
    ab=ObservableRegion(:ab,(:a,:b),pab);abc=ObservableRegion(:abc,(:a,:b,:c),pabc)
    ia=RegionInclusion(a,ab,AlgebraHomomorphism(pa,pab,(a=pab.generators.a,)))
    ib=RegionInclusion(b,ab,AlgebraHomomorphism(pb,pab,(b=pab.generators.b,)))
    iab=RegionInclusion(ab,abc,AlgebraHomomorphism(pab,pabc,(a=pabc.generators.a,b=pabc.generators.b)))
    @test apply_map(compose(iab,ia),pa.generators.a)==pabc.generators.a
    @test apply_map(identitymap(a),pa.generators.a)==pa.generators.a
    comm=commutator(pab.generators.a,pab.generators.b)
    @test normalform(comm).op!==:zero
    locality=declare_locality(ia,ib)
    strategy=RewriteStrategy(locality.presentation,RelationRewrite(only(locality.relations);leading=pab.generators.b*pab.generators.a))
    @test normalform(comm;strategy).op===:zero
    @test isempty(pab.relations)
    @test_throws ArgumentError declare_locality(ia,ia)
    @test_throws ArgumentError RegionInclusion(ab,abc,AlgebraHomomorphism(pab,pabc,(a=pabc.generators.a,b=pabc.generators.a)))
    @test_throws ArgumentError compose(ia,iab)
    starfree=AlgebraPresentation(:starfree;generators=(:z,),dagger=true)
    starreal=AlgebraPresentation(:starreal;generators=(:z,),dagger=true,selfadjoint=(:z,))
    sf=ObservableRegion(:sf,(:a,),starfree);sr=ObservableRegion(:sr,(:a,:b),starreal)
    @test_throws ArgumentError RegionInclusion(sf,sr,AlgebraHomomorphism(starfree,starreal,(z=starreal.generators.z,)))
end
@testset "declared smeared test span" begin
    field=SmearedField(:field,(:f,:g),[2 1;1 3])
    q=smear(field,(1,2));p=smear(field,(3,4);kind=:momentum)
    @test normalform(commutator(q,p)-40im*identitymap(field.algebra.object);strategy=field_strategy(field)).op===:zero
    @test normalform(commutator(q,p)).op!==:zero
    @test normalform(commutator(field.q[1],field.q[2]);strategy=field_strategy(field)).op===:zero
    @test normalform(commutator(field.p[1],field.p[2]);strategy=field_strategy(field)).op===:zero
    @test q'==q
    @test_throws ArgumentError SmearedField(:bad,(:a,:b),[1 0;0 0])
    @test_throws ArgumentError SmearedField(:bad,(:a,:b),[1 1;0 1])
    @test_throws ArgumentError smear(field,(im,1))
    @test_throws ArgumentError smear(field,(1,))
end
@testset "rational polynomial rings, pullback and semilinear modules" begin
    r=PolynomialRing(:R,(:x,:y));s=PolynomialRing(:S,(:u,));t=PolynomialRing(:T,(:v,))
    x,y=values(ring_generators(r));u=ring_generators(s).u;v=ring_generators(t).v
    @test (x+y)^2==x^2+2x*y+y^2
    @test hash((x+y)^2)==hash(x^2+2x*y+y^2)
    @test x*y==y*x
    @test_throws ArgumentError x+u
    @test_throws ArgumentError polynomial(r,0.5)
    @test_throws ArgumentError polynomial(r,sin(x.expression))
    @test_throws ArgumentError x^(-1)
    @test_throws ArgumentError polynomial(r,u.expression)
    f=RingMap(r,s,(x=u^2,y=u+1));g=RingMap(s,t,(u=v+2,))
    @test apply_map(f,x*y)==u^2*(u+1)
    @test apply_map(compose(g,f),x+y)==apply_map(g,apply_map(f,x+y))
    @test apply_map(identitymap(r),x)==x
    swap=RingMap(r,r,(x=y,y=x))
    @test apply_map(swap,x+2y)==y+2x
    cf=CoordinateMap(AffineChart(s),AffineChart(r),f)
    cg=CoordinateMap(AffineChart(t),AffineChart(s),g)
    @test pullback(compose(cf,cg),x)==pullback(cg,pullback(cf,x))
    @test domain(compose(cf,cg))==AffineChart(t)
    @test_throws ArgumentError CoordinateMap(AffineChart(r),AffineChart(s),f)
    m=FreeModule(r,2);n=FreeModule(s,2);o=FreeModule(t,2)
    a=ModuleMap(m,n,f,[u 1;0 u^2]);b=ModuleMap(n,o,g,[1 v;0 1])
    w=ModuleElement(m,(x,y))
    @test apply_map(a,x*w)==apply_map(f,x)*apply_map(a,w)
    @test apply_map(compose(b,a),w)==apply_map(b,apply_map(a,w))
    @test apply_map(identitymap(m),w)==w
    bc=base_change(f,m)
    @test bc.target==base_change(f,m).target
    @test apply_map(bc.map,w)==ModuleElement(bc.target,(u^2,u+1))
    restricted=restrict_scalars(f,n);nw=ModuleElement(n,(u,1))
    @test scalar_action(restricted,x,nw)==u^2*nw
    @test_throws ArgumentError restrict_scalars(f,m)
    @test_throws ArgumentError base_change(f,n)
    @test_throws ArgumentError apply_map(a,nw)
    @test_throws ArgumentError ModuleElement(m,(x,))
    for value in (x,f,cf,w,a,restricted)
        @test_throws ArgumentError adjoint(value)
    end
end
