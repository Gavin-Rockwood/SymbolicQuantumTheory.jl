using SymbolicQuantumTheory
using Symbolics: @variables

# An algebra and a state need no invented configuration bundle.
observables=AlgebraPresentation(:spin;generators=(:z,),dagger=true,selfadjoint=(:z,))
z=observables.generators.z
rep=MatrixRepresentation(observables,(z=[1 0;0 -1],))
state=AlgebraicState(rep,[1 0;0 0])
theory=QuantumTheory(:algebraic_spin;representation=rep)
@assert theory.geometry===nothing
@assert state_value(state,z)==1

# History and configuration have separate roles; neither is inferred from QExpr.
configuration=DiscreteBase((:left,:right))
history=DiscreteBase((0,1,2))
wave_bundle=Bundle(:wavefunction,configuration;fiber_model=FiberModel(1;pairing=:standard),
    role=:wavefunction,triviality=:trivial)
wave_model=hilbert_sections(wave_bundle;measure=measure_on(configuration,CountingMeasure((:left,:right))))
mechanics=QuantumTheory(:mechanics;role=:mechanics,geometry=wave_bundle,history_base=history,state_model=wave_model)
@assert state_dimension(mechanics.state_model)==2
spin=finite_hilbert_model(:spin,2)
chain=lattice_theory(:chain,DiscreteBase((:a,:b)),spin)
xa=lattice_operator(chain,:a,[0 1;1 0])
zb=lattice_operator(chain,:b,[1 0;0 -1])
@assert normalform(commutator(xa,zb);space=chain.state_model).op===:zero

# Finite test-function span with explicitly selected CCR; no continuum vacuum.
field=SmearedField(:canonical_field,(:f,:g),[1 0;0 1])
q=smear(field,(1,2));p=smear(field,(3,4);kind=:momentum)
@assert normalform(commutator(q,p)-11im*identitymap(field.algebra.object);strategy=field_strategy(field)).op===:zero

# Chosen invertible frames make parameter transport meaningful.
@variables t
moving=occurrence(spin;name=:moving)
e11=matrix_unit(spin,moving,1,1);e22=matrix_unit(spin,moving,2,2)
e12=matrix_unit(spin,moving,1,2);e21=matrix_unit(spin,moving,2,1)
u=((1-t^2)*(e11+e22)+2t*(e21-e12))/(1+t^2)
frame=FiberTransport(spin,moving,u,u';unitary=true)
z_moving=finite_map(:Z,moving,moving,[1 0;0 -1])
z_reference=pullback(z_moving,frame)
@assert normalform(differentiate(z_reference,t)-commutator(z_reference,transport_connection(frame,t);space=spin);space=spin).op===:zero

# Isotony composes algebra inclusions. Locality is an additional declaration.
pa=AlgebraPresentation(:a;generators=(:a,));pb=AlgebraPresentation(:b;generators=(:b,))
pab=AlgebraPresentation(:ab;generators=(:a,:b));pabc=AlgebraPresentation(:abc;generators=(:a,:b,:c))
ra=ObservableRegion(:a,(:a,),pa);rb=ObservableRegion(:b,(:b,),pb)
rab=ObservableRegion(:ab,(:a,:b),pab);rabc=ObservableRegion(:abc,(:a,:b,:c),pabc)
ia=RegionInclusion(ra,rab,AlgebraHomomorphism(pa,pab,(a=pab.generators.a,)))
ib=RegionInclusion(rb,rab,AlgebraHomomorphism(pb,pab,(b=pab.generators.b,)))
iab=RegionInclusion(rab,rabc,AlgebraHomomorphism(pab,pabc,(a=pabc.generators.a,b=pabc.generators.b)))
@assert apply_map(compose(iab,ia),pa.generators.a)==pabc.generators.a
locality=declare_locality(ia,ib)
local_order=RewriteStrategy(locality.presentation,RelationRewrite(only(locality.relations);leading=pab.generators.b*pab.generators.a))
@assert normalform(commutator(pab.generators.a,pab.generators.b);strategy=local_order).op===:zero
@assert normalform(commutator(pab.generators.a,pab.generators.b)).op!==:zero

# Polynomial scalars and semilinear module maps use the same map protocols.
r=PolynomialRing(:R,(:x,));s=PolynomialRing(:S,(:u,));k=PolynomialRing(:K,(:v,))
x=ring_generators(r).x;u_poly=ring_generators(s).u;v=ring_generators(k).v
phi=RingMap(r,s,(x=u_poly^2,));psi=RingMap(s,k,(u=v+1,))
f=CoordinateMap(AffineChart(s),AffineChart(r),phi)
g=CoordinateMap(AffineChart(k),AffineChart(s),psi)
@assert pullback(compose(f,g),x)==(v+1)^2
module_r=FreeModule(r,2)
changed=base_change(phi,module_r)
section=ModuleElement(module_r,(x,1))
@assert apply_map(changed.map,section)==ModuleElement(changed.target,(u_poly^2,1))
restricted=restrict_scalars(phi,changed.target)
@assert scalar_action(restricted,x,apply_map(changed.map,section))==u_poly^2*apply_map(changed.map,section)
println("Theory examples: algebraic state, mechanics, lattice, smeared fields, transport, locality and polynomial modules verified.")
