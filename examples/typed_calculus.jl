using SymbolicQuantumTheory
using Symbolics: @variables
@variables λ t Δ g
model=finite_hilbert_model(:spin,2)
X=finite_map(:X,model,model,[0 1;1 0])
Z=finite_map(:Z,model,model,[1 0;0 -1])
# Formal ordered calculus does not apply the model's matrix identities implicitly.
polynomial=power_series(exp(λ*X);parameter=λ,order=2)
@assert normalform(polynomial-identitymap(model.object)-λ*X-λ^2*X^2/2).op===:zero
@assert normalform(X^2;space=model)==identitymap(model.object)
state=ket(:up,model;amplitudes=(1,0))
@assert expectation(Z,state;model)==1
blocks=BlockDecomposition(model;blocks=((1,),(2,)))
result=schrieffer_wolff(Δ*Z/2+λ*g*X;parameter=λ,order=2,decomposition=blocks)
@assert result.residual.op===:zero
@assert normalform(result.effective_hamiltonian-(Δ/2+λ^2*g^2/Δ)*Z;space=model).op===:zero
frame=frame_transform(Z,exp(-im*λ*t*Z);time=t,parameter=λ,order=2,space=model)
@assert normalform(frame-(1+λ)*Z;space=model).op===:zero
println("Typed calculus: formal series, explicit finite reduction, states, SW and frame connection passed.")
