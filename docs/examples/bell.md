# How can two locally random measurements agree?

Alice and Bob each measure one qubit along the same axis. Each sees a random sign. Can they still predict each other's results perfectly?

## Prepare a pair

The operator $\hat Z$ returns $+1$ on $|0\rangle$ and $-1$ on $|1\rangle$. The operator $\hat X$ exchanges the two states. We will prepare a superposition with just two possible pairs of labels, $00$ and $11$.

$$
|\psi\rangle = \frac{1+i}{2}\bigl(|00\rangle+|11\rangle\bigr).
$$

The amplitude looks unusual because we want exact arithmetic. Its squared magnitude is $1/4+1/4=1/2$. Both terms have the same phase, so the outcome probabilities agree with those of the usual Bell state.

```@example bell
using SymbolicQuantumTheory

@algebra Qubit HilbertSpace(:pair_member; dimension=2) begin
    @operator X :unitary
    @operator Z :hermitian
    @basis z(n ∈ 0:1) begin
        @action X => z(1 - n)
        @eigen Z => 1 - 2 * n
    end
end

@assert ket(0, Qubit; basis=:z) == Qubit.z(0) # hide
q1, q2 = Qubit(:q1), Qubit(:q2)
a = q1.z(0) * q2.z(0)
b = q1.z(1) * q2.z(1)
amplitude = 1 // 2 + (1 // 2) * im
ψ = amplitude * (a + b);
```

## Compare the signs

The average of Alice's sign is zero. For the product of the signs, the $00$ outcome contributes $(+1)(+1)$ and the $11$ outcome contributes $(-1)(-1)$. Both products equal one.

Try flipping Alice's qubit before either measurement. The three-argument `expectation` inserts that operation before measuring the product.

```@example bell
norm_squared = squared_norm(ψ)
local_z = expectation(ψ, q1.Z)
joint_z = expectation(ψ, q1.Z * q2.Z)
flipped_joint_z = expectation(ψ, q1.X, q1.Z * q2.Z)

@assert norm_squared == simplify(ψ' * ψ) == 1 # hide
@assert (local_z, joint_z, flipped_joint_z) == (0, 1, -1) # hide
(; norm_squared, local_z, joint_z, flipped_joint_z)
```

The joint expectation changes from $+1$ to $-1$. After the flip the only possible pairs are $10$ and $01$, so the signs always disagree.

## Select one outcome

What happens if Alice gets zero in the original state? The projector onto her zero state keeps only the $00$ term. Use the identity on each qubit for the evolution.

```@example bell
I₁ = operator(identitymap(q1.space))
I₂ = operator(identitymap(q2.space))
P = q1.z(0) * q1.z(0)'
result = measurement(ψ, I₁ * I₂, P)

@assert result.probability == squared_norm(result.projected) == 1 // 2 # hide
@assert result.complement == squared_norm((I₁ - P) * ψ) == 1 // 2 # hide
@assert simplify(result.projected) == amplitude * a # hide
simplify(result.projected)
```

The retained ket still carries the original amplitude. Its squared length is $1/2$, the probability of the selected outcome. If that outcome occurs, Bob will certainly get zero.

## Reduced state

Now discard Bob's qubit without learning his result. This is a different question. We form the joint density operator and trace over `q2`. The argument of `ptrace` names the system we discard.

```@example bell
ρ = density(ψ)
ρₐ, ρᵦ = ptrace(ρ, q2), ptrace(ρ, q1.space)
matrixₐ, matrixᵦ = operator_matrix(ρₐ, q1.z), operator_matrix(ρᵦ, q2.z)
@assert matrixₐ == matrixᵦ == [1//2 0; 0 1//2] # hide
@assert simplify(tr(ρₐ)) == simplify(tr(ρᵦ)) == simplify(tr(ρ)) == 1 # hide
@assert simplify(tr(expand(q1.Z * ρₐ))) == expectation(ψ, q1.Z) == 0 # hide
matrixₐ
```

The diagonal entries give equal probabilities. The off-diagonal entries vanish. Alice's reduced state is $\hat I/2$, so her local data alone reveal no preferred direction.

A classical mixture of $00$ and $11$ gives the same sign correlations along this axis. To tell the states apart, we need another measurement. The [density operator guide](../guide/density.md) explains what information survives a partial trace.
