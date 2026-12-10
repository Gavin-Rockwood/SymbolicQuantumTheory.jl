using SymbolicQuantumTheory

# Sections of a rank-one bundle over three sites have dimension three.
sites=DiscreteBase(1:3)
B=Bundle(:wavefunction,sites;fiber_model=FiberModel(1;pairing=:standard),
    role=:wavefunction,triviality=:trivial)
μ=measure_on(sites,CountingMeasure(1:3);weights=(1,2,3))
H=hilbert_sections(B;measure=μ)
ψ=section(H,(1,2,3))
K=kernel_operator(H,[1 2 0;0 1 1;3 0 1])
@assert state_dimension(H)==3
@assert section_innerproduct(ψ,ψ)==36
@assert section_innerproduct(ψ,apply_map(K,ψ))≈section_innerproduct(apply_map(K',ψ),ψ)

# A point-bundle model connects to the established symbolic Pauli operations.
spin_model=point_hilbert_model(:spin;dimension=2)
spin=HilbertSpace(spin_model;algebra=pauli_algebra())
sx,sy,sz=values(operators(spin))
P=AlgebraPresentation(:spin;generators=(:x,:y,:z),dagger=true,selfadjoint=(:x,:y,:z))
x,y,z=values(algebra_generators(P))
P=with_relations(P,(AlgebraRelation(x*y,im*z),))
ρ=OperatorRepresentation(P,spin,(x=sx,y=sy,z=sz))
@assert normalform(represent(x*y-im*z,ρ)).op===:zero

# The continuous realization declares Lebesgue L2 completion and Schwartz domain.
oscillator=ContinuousSpace(configuration_line_model(:oscillator))
@assert space_model(oscillator).analytic.operator_domain===:Schwartz
@assert geometric_origin(oscillator).role===:wavefunction
println("Geometric models: weighted finite sections, spin realization, and formal oscillator passed.")
