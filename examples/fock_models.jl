using SymbolicQuantumTheory
using LinearAlgebra: I
ctx=MapContext(:occupation_models;linear=true,dagger=true,monoidal=true,symmetric=true)
modes=finite_hilbert_model(:two_modes,2;context=ctx)
fermions=fock_model(modes;statistics=:fermion)
c1,c2=fock_annihilation(fermions,1),fock_annihilation(fermions,2)
@assert finite_matrix(anticommutator(c1,c2),fermions)==zeros(Int,4,4)
@assert finite_matrix(anticommutator(c2,c2'),fermions)==Matrix{Int}(I,4,4)
@assert finite_matrix(c2*fock_ket(fermions,(1,1)),tensor_unit_model(ctx),fermions)==[0;0;-1;0;;]

bosons=fock_model(modes;cutoff=2)
a=fock_annihilation(bosons,1)
@assert finite_matrix(commutator(a,a'),bosons)!=Matrix{Int}(I,6,6)
energy=finite_map(:energy,modes,modes,[2 0;0 3])
lifted=fock_generator_lift(energy,fermions)
@assert tr(lifted;model=fermions)==10

one=finite_hilbert_model(:one,1;context=ctx);other=occurrence(one)
left,right=fock_model(one;statistics=:fermion),fock_model(other;statistics=:fermion)
whole=fock_model(direct_sum_model(one,other);statistics=:fermion)
factor=fock_factorization(whole,left,right)
@assert finite_matrix(factor'*factor,whole)==Matrix{Int}(I,4,4)
product=tensor_model(left,right)
local_left=fock_embed(fock_annihilation(left,1),product,1)
local_right=fock_embed(fock_annihilation(right,1),product,2)
@assert finite_matrix(anticommutator(local_left,local_right),product)==zeros(Int,4,4)
println("Finite Fock models: CAR, parity strings, cutoff boundary, lifts and factorization passed.")
