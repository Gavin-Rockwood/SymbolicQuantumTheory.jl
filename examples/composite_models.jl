using SymbolicQuantumTheory
using LinearAlgebra: I

ctx=MapContext(:finite_systems;linear=true,dagger=true,monoidal=true,symmetric=true)
spin=finite_hilbert_model(:spin,2;context=ctx)
left,right=occurrence(spin;name=:left),occurrence(spin;name=:right)
pair=tensor_model(left,right)
X=finite_map(:X,left,left,[0 1;1 0])
Z=finite_map(:Z,right,right,[1 0;0 -1])
XL,ZR=embed(X,pair,1),embed(Z,pair,2)
@assert normalform(XL*ZR-ZR*XL).op===:zero
@assert left!=right

# Cups and caps are actual rectangular maps; their composition obeys the snake law.
snake=tensor(identitymap(left.object),evaluation(left))*tensor(coevaluation(left),identitymap(left.object))
@assert finite_matrix(snake,left)==Matrix{Int}(I,2,2)

# The maximally entangled state has a maximally mixed one-factor reduction.
bell=finite_map(:rho,pair,pair,[1 0 0 1;0 0 0 0;0 0 0 0;1 0 0 1]//2)
reduced=partialtrace(bell,2;model=pair)
@assert finite_matrix(reduced,left)==Matrix{Rational{Int}}(I,2,2)/2
@assert tr(bell;model=pair)==1

sumspace=direct_sum_model(left,right)
i1,i2=inclusion(sumspace,1),inclusion(sumspace,2)
@assert finite_matrix(i1*i1'+i2*i2',sumspace)==Matrix{Int}(I,4,4)

basis=[1 0;0 0;0 0;0 1]
sector=sector_model(pair,basis*basis';basis,name=:even)
@assert state_dimension(sector)==2
@assert finite_matrix(sector_projector(sector),pair)==basis*basis'
println("Finite composites: occurrences, independent embeddings, duality, partial trace and sectors passed.")
