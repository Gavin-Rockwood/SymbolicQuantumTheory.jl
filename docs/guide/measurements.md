# Measurements

[Documentation home](../README.md)

Use `squared_norm(ψ)` for the overlap of a ket with itself and `expectation(ψ, A)` for the scalar product `ψ' * A * ψ`. With unitary evolution `U`, `expectation(ψ, U, A)` inserts `U` before the operator and `U'` after it.

For a normalized ket, a unitary `U`, and an orthogonal projection `P`, `measurement(ψ, U, P)` returns the probability of the projected outcome, its complement, and the projected ket. The returned ket retains the projected amplitude. Its squared norm equals the probability of that outcome.

```julia
using SymbolicQuantumTheory

C = ComplexField()
H = InnerProductSpace(VectorSpace(:Qubit, C), :standard;
                      properties=(FiniteDimensional(C, 2),))
e₁, e₂ = basis_vector(H, 1), basis_vector(H, 2)
ψ = ket((3 // 5) * e₁ + (4 // 5) * e₂; properties=(Normalized(),))
first_basis_ket = ket(e₁)
P = first_basis_ket * adjoint(first_basis_ket)
I_H = operator(identitymap(H))

result = measurement(ψ, I_H, P)
@assert evaluate(P, e₂) == zero(H)
@assert result.probability == 9 // 25
@assert result.complement == 16 // 25
@assert ket_vector(result.projected) == (3 // 5) * e₁
@assert squared_norm(result.projected) == result.probability
```

Here the identity map plays the role of `U`. The outer product of the first basis ket with its bra projects onto that direction.

On a joint ket, a projection on one system acts on its factor. The [Bell state notebook](../../examples/joint_measurement.ipynb) checks that projecting one qubit selects a correlated pair of basis states. The [symbolic measurement notebook](../../examples/symbolic_measurements.ipynb) follows the corresponding chain of maps.

Next, compute [finite representations](representations.md).
