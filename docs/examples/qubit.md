# How likely is a qubit measurement outcome?

Suppose a qubit has amplitude $3/5$ along one direction and $4/5$ along a perpendicular direction. If you measure in that basis, how often will you see the first outcome?

## Prepare the state

Call the two unit vectors $e_1$ and $e_2$. A ket represents the prepared state. We can check its normalization by hand because the vectors are orthogonal.

$$
|\psi\rangle=\frac35|e_1\rangle+\frac45|e_2\rangle,
\qquad
\langle\psi|\psi\rangle=\frac{9}{25}+\frac{16}{25}=1.
$$

In Julia, `3 // 5` is an exact fraction. We tell the package that the state is normalized using `Normalized()`. The calculation above justifies the declaration.

```@example qubit
using SymbolicQuantumTheory

C = ComplexField()
H = InnerProductSpace(VectorSpace(:Qubit, C), :standard;
                      properties=(FiniteDimensional(C, 2),))
e₁, e₂ = basis_vector(H, 1), basis_vector(H, 2)
ψ = ket((3 // 5) * e₁ + (4 // 5) * e₂; properties=(Normalized(),))
ψ
```

## Ask a yes or no question

The projector $\hat P=|e_1\rangle\langle e_1|$ keeps the first component. Try it on $e_2$ first. The inner product $\langle e_1|e_2\rangle$ is zero, so nothing survives. We use the identity for the evolution because we measure immediately after preparation.

```@example qubit
first_basis_ket = ket(e₁)
P = first_basis_ket * adjoint(first_basis_ket)
I_H = operator(identitymap(H))

result = measurement(ψ, I_H, P)
@assert evaluate(P, e₂) == zero(H) # hide
@assert result.probability == 9 // 25 # hide
@assert result.complement == 16 // 25 # hide
@assert ket_vector(result.projected) == (3 // 5) * e₁ # hide

(; yes=result.probability, no=result.complement,
   projected_vector=ket_vector(result.projected))
```

Read the projected vector first. It has length $3/5$, so its squared length gives the probability **9/25**. The other outcome has probability **16/25**. The projected vector still carries the amplitude of the outcome. Divide it by its length to get the normalized state conditioned on that outcome.

## Can we square the length for any operator?

Try half the identity. It scales every vector by $1/2$. Predict the overlap with the original state and the squared length after scaling.

```@example qubit
half = (1 // 2) * I_H
mean_value = expectation(ψ, I_H, half)
norm_squared = squared_norm(half * I_H * ψ)

@assert mean_value == 1 // 2 # hide
@assert norm_squared == 1 // 4 # hide

(; expectation=mean_value, norm_squared)
```

The overlap is $1/2$ and the squared length is $1/4$. The projector gave the same number both ways because $\hat P^\dagger\hat P=\hat P$. Half the identity fails that test.

The [measurement guide](../guide/measurements.md) explains the conditions for a projective measurement. To follow two correlated outcomes, try the [Bell pair](bell.md).
