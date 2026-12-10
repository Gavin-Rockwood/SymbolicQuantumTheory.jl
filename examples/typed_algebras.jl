using SymbolicQuantumTheory

# Objects and arrows need no Hilbert space or geometric bundle.
maps=MapContext(:maps;linear=true,dagger=true,monoidal=true)
A,B,C=(MapObject(maps,n) for n in (:A,:B,:C))
f=morphism(:f,A,B)
g=morphism(:g,B,C)
@assert signature(compose(g,f))==MorphismSignature(A,C)
@assert g*f==compose(g,f)
@assert f*identitymap(A)==f
@assert (g*f)'==f'*g'

# Defining a relation does not install an orientation or a global rewrite rule.
free=AlgebraPresentation(:canonical;generators=(:X,:P),dagger=true,selfadjoint=(:X,:P))
X,P=values(algebra_generators(free))
unit=identitymap(free.object)
ccr=AlgebraRelation(X*P-P*X,im*unit;label=:dimensionless_CCR)
canonical=with_relations(free,(ccr,))
px_order=RewriteStrategy(canonical,RelationRewrite(ccr;leading=P*X))
canonical_result=normalform(P^2*X;strategy=px_order)
@assert canonical_result==normalform(X*P^2-2im*P)
@assert normalform(P*X)==P*X

# A finite Pauli representation verifies all nine defining products exactly.
free_spin=AlgebraPresentation(:spin_algebra;generators=(:x,:y,:z),dagger=true,selfadjoint=(:x,:y,:z))
x,y,z=values(algebra_generators(free_spin))
spin_unit=identitymap(free_spin.object)
relations=(AlgebraRelation(x*x,spin_unit),AlgebraRelation(y*y,spin_unit),AlgebraRelation(z*z,spin_unit),
    AlgebraRelation(x*y,im*z),AlgebraRelation(y*z,im*x),AlgebraRelation(z*x,im*y),
    AlgebraRelation(y*x,-im*z),AlgebraRelation(z*y,-im*x),AlgebraRelation(x*z,-im*y))
spin=with_relations(free_spin,relations)
spin_order=RewriteStrategy(spin,(RelationRewrite(r;leading=r.left) for r in relations)...)
pauli=MatrixRepresentation(spin,(x=[0 1;1 0],y=[0 -im;im 0],z=[1 0;0 -1]))
pauli_result=normalform(x*y;strategy=spin_order)
@assert pauli_result==im*z
@assert represent(x*y,pauli)==represent(pauli_result,pauli)
@assert represent((x+y)^2,pauli)==[2 0;0 2]

# A valid nonfaithful representation: evaluation kills a free generator, but the
# abstract algebra still has that generator. No relation leaks back from matrices.
source=AlgebraPresentation(:source;generators=(:a,:b))
a,b=values(algebra_generators(source))
evaluation=MatrixRepresentation(source,(a=zeros(Int,2,2),b=[1 0;0 1]))
@assert represent(a,evaluation)==zeros(Int,2,2)
@assert normalform(a)==a
@assert isempty(source.relations)
