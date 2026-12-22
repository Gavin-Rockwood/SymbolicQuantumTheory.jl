# Measurements

How often will a measurement of a qubit return label zero? Start with a normalized state and an operator that projects onto the outcome. The probability is the squared norm of the projected state.

## Compute an expectation

`squared_norm(ψ)` calculates $\langle\psi|\psi\rangle$. `expectation(ψ, A)` calculates $\langle\psi|\hat A|\psi\rangle$. For the state with amplitudes $3/5$ and $4/5$, the norm is one since $(3/5)^2+(4/5)^2=1$.

```@example guide-measurements
using SymbolicQuantumTheory

@algebra Qubit HilbertSpace(:qubit; dimension=2) begin
    @operator X :unitary :hermitian
    @operator Z :hermitian
    @basis z(n ∈ 0:1) begin
        @action X => z(1 - n)
        @eigen Z => 1 - 2n
    end
end

ψ = (3 // 5) * Qubit.z(0) + (4 // 5) * Qubit.z(1)
mean_z = expectation(ψ, Qubit.Z)
@assert squared_norm(ψ) == 1 # hide
@assert mean_z == -7 // 25 # hide
mean_z
```

The mean is negative because label one has the greater weight and has eigenvalue $-1$. For an unnormalized state, `expectation` returns the same quadratic expression and does not divide by the norm. With a unitary `U`, the three-argument form `expectation(ψ, U, A)` evaluates the expectation after evolving the state by `U`.

## Project onto an outcome

The probability calculation needs a normalized state, a unitary evolution and an orthogonal projector. Here the amplitudes establish normalization, and the identity is unitary. For a purely symbolic input, declare the corresponding properties `Normalized()`, `Unitary()` and `OrthogonalProjection()` when the problem supplies those facts.

The outer product $|0\rangle\langle0|$ is the orthogonal projector for outcome zero. Take the identity for the evolution before measurement. `measurement` returns the probability, its complement, and the projected ket with its original amplitude.

```@example guide-measurements
P = Qubit.z(0) * Qubit.z(0)'
I_q = operator(identitymap(Qubit.space))
result = measurement(ψ, I_q, P)
@assert result.probability == 9 // 25 # hide
@assert result.complement == 16 // 25 # hide
@assert simplify(result.projected) == (3 // 5) * Qubit.z(0) # hide
@assert squared_norm(result.projected) == result.probability # hide
(result.probability, result.complement)
```

Predict what happens when the evolution is a flip. It exchanges the two amplitudes, so the probability for outcome zero becomes $16/25$.

```@example guide-measurements
flipped = measurement(ψ, Qubit.X, P)
@assert flipped.probability == 16 // 25 # hide
flipped.probability
```

## What if only the phase changes?

Multiplying the whole ket by $i$ multiplies its bra by $-i$. The factors cancel in $\langle\psi|\hat P|\psi\rangle$, so the probability stays $9/25$. The same reasoning applies to any global phase. For a symbolic real angle, `unit_phase(θ)` carries the property `UnitModulus()`. A phase applied to just one component can change interference in a different basis.

## Inspect the calculation

For a single system, reading `result.probability` or `result.projected` uses the symbolic expression. To see the formal map for the probability, ask for `result.map`. The first request for a formal field builds and saves the evidence for that result. This includes `result.scalar`, the Gram products, the projection laws and `result.relations`. If the probability is symbolic, the relations record bounds such as `Nonnegative()` and `AtMost(1)`.

Single-system results support named fields. Use `NamedTuple(result)` when you need the complete record, including its formal evidence. For a joint system, see [Bell correlations](../examples/bell.md) for a projector acting on one qubit of a pair and [inner products and projections](../core/adjoints.md) for the meaning of orthogonal projection.
