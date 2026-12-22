# How does a drive change the effective Hamiltonian?

A harmonic drive can couple two states even when it is off resonance. Find the second-order energy shift and see why the same perturbative elimination leaves the transition in place at resonance.

## Find the detuning in the generator equation

Take a two-level system with unperturbed Hamiltonian $\hat Z$ and eigenvalues $-1,+1$. In units with $\hbar=1$, the excitation gap is two. Let $\hat D$ raise the lower state to the upper one and write $\hat T(t)=e^{-i\omega t}\hat D$. Drive with $g\hat V(t)=g(\hat T(t)+\hat T(t)^\dagger)$.

The first-order generator cancels $\hat V$ in the transformed Hamiltonian. With the state convention in the [frame guide](../guide/frames.md), its coefficient $\hat S_1$ obeys

$$
\hat V+[\hat S_1,\hat Z]+i\dot{\hat S}_1=0.
$$

Here $[\hat Z,\hat T]=2\hat T$ and $i\dot{\hat T}=\omega\hat T$. A trial generator proportional to $\hat T-\hat T^\dagger$ therefore contributes $-(2-\omega)$ times the corresponding drive. The denominator is the detuning $\Delta=2-\omega$. Away from resonance, the generator is $\hat S_1=(\hat T-\hat T^\dagger)/\Delta$.

## Compute the off-resonant shift

Use a local nonzero fact to establish that the symbolic detuning may be divided into. Pass `time=t` to include the derivative term in the solver.

```@example example-driven
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra DrivenQubit HilbertSpace(:driven_qubit; dimension=2) begin
    @operator Z :hermitian
    @operator D U
    @adjoints D => U
    @commutators begin
        [Z, D] => 2D
        [Z, U] => -2U
        [D, U] => Z
    end
    @basis level(n ∈ 0:1) begin
        @eigen Z => 2n - 1
        @action D => (1 - n) * level(1 - n)
        @action U => n * level(1 - n)
    end
end

@variables g t ω
T = exp(-im * ω * t) * DrivenQubit.D
V = T + T'
Δ = 2 - ω
facts = Relations(assumptions=(Assumption(Δ, Nonzero()),))
sw = schrieffer_wolff(DrivenQubit.Z, V; parameter=g, time=t, relations=facts, order=2)
sw.effective_hamiltonian
```

The second-order shift is $g^2[\hat S_1,\hat V]/2=g^2\hat Z/\Delta$. The two diagonal shifts are opposite, because the two eigenvalues of $\hat Z$ are opposite. Predict what happens on changing the drive from $\omega=3/2$ to $5/2$. The detuning changes sign, so both shifts reverse.

Check the prediction and compare the Hamiltonian with replay of the computed frame. At these two detunings, use $g=1/100$ for the matrix check. The numerical comparison tests the two expressions through the same retained order.

```@example example-driven
matrix_at(A, frequency) = operator_matrix(
    numerical(substitute(A, Dict(g => 1 // 100, t => 1 // 5, ω => frequency))),
    DrivenQubit.level)
replayed = frame_transform(DrivenQubit.Z + g * V, sw)
predicted = (1 + g^2 / Δ) * DrivenQubit.Z
for frequency in (3 // 2, 5 // 2) # hide
    @assert isapprox(matrix_at(sw.effective_hamiltonian, frequency), # hide
                     matrix_at(predicted, frequency); atol=1e-12) # hide
    @assert isapprox(matrix_at(replayed, frequency), # hide
                     matrix_at(predicted, frequency); atol=1e-12) # hide
end # hide
(matrix_at(sw.effective_hamiltonian, 3 // 2)[2, 2],
 matrix_at(sw.effective_hamiltonian, 5 // 2)[2, 2])
```

Applying `transform` to an observable uses the same generator by conjugation. Its first-order correction for $\hat Z$ is $-2g\hat V/\Delta$. The derivative term belongs to Hamiltonian replay.

```@example example-driven
dressed = transform(DrivenQubit.Z, sw)
predicted_dressed = (1 - 2g^2 / Δ^2) * DrivenQubit.Z - (2g / Δ) * V
@assert isapprox(matrix_at(dressed, 3 // 2), matrix_at(predicted_dressed, 3 // 2); atol=1e-12) # hide
dressed
```

## Keep the resonant transition

At $\omega=2$, a generator divided by $\Delta$ would be singular. Solve the resonant problem directly. The drive belongs to the retained sector, and the solver returns the original driven Hamiltonian through order two.

```@example example-driven
R = exp(-2im * t) * DrivenQubit.D
resonant_drive = R + R'
resonant = schrieffer_wolff(DrivenQubit.Z, resonant_drive; parameter=g, time=t, order=2)
@assert isapprox(matrix_at(resonant.generator, 2), zeros(2, 2); atol=1e-12) # hide
@assert isapprox(matrix_at(resonant.effective_hamiltonian, 2), # hide
                 matrix_at(DrivenQubit.Z + g * resonant_drive, 2); atol=1e-12) # hide
resonant.effective_hamiltonian
```

A nonzero detuning permits the algebraic division. For the off-resonant expansion to predict small corrections, the drive matrix element $g$ must also be small compared with $|\Delta|$. See [effective Hamiltonians](../guide/effective.md) for the solver choices and [the rotating-wave example](rwa.md) for frequency selection after an exact change of frame.
