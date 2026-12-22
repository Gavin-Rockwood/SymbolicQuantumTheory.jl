# How does weak exchange shift two qubit frequencies?

Two detuned qubits can exchange an excitation. In the weak-coupling regime, the interaction shifts their levels and changes the operator used to measure a qubit in the new frame. Compare a second-order [Schrieffer–Wolff calculation](../guide/effective.md) with direct two-qubit matrix conjugation.

## Identify the two exchanging levels

Use $\hat H_0=3\hat Z_a+\hat Z_b$, where $\hat Z|n\rangle=(1-2n)|n\rangle$. In basis order $|00\rangle,|01\rangle,|10\rangle,|11\rangle$, the energies are $4,2,-2,-4$. The interaction moves between $|01\rangle$ and $|10\rangle$ with matrix element $g$, so the gap is four. A virtual round trip shifts the level of energy $2$ by $g^2/4$ and the level of energy $-2$ by $-g^2/4$.

```@example example-dispersive
using SymbolicQuantumTheory
using LinearAlgebra: Diagonal, exp

@algebra Qubit HilbertSpace(:dispersive_qubit; dimension=2) begin
    @operator Z :hermitian
    @operator raise lower
    @adjoints raise => lower
    @basis z(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
        @action raise => (1 - n) * z(1 - n)
        @action lower => n * z(1 - n)
    end
end

a, b = Qubit(:a), Qubit(:b)
basis = (a.z, b.z)
H0 = 3a.Z + b.Z
V = a.lower * b.raise + a.raise * b.lower
g = 1 // 20
sw = schrieffer_wolff(H0, V; basis, parameter=g)
shift = operator_matrix(sw.hamiltonian_coefficients[3], basis)
@assert shift == Diagonal([0, 1//4, -1//4, 0]) # hide
operator_matrix(sw.effective_hamiltonian, basis)
```

The middle diagonal entries move apart. The first and last levels have no exchange partner, so their entries stay at $4$ and $-4$. For this finite solve, `basis` supplies the complete orthonormal basis. Optional `blocks` can tell the solver to retain a degenerate subspace together.

## Compare the Hamiltonian and a measured operator

Turn the solved generator into a small numerical matrix and exponentiate it to obtain $W=e^{-S}$. Compare $W^\dagger H W$ with the second-order Hamiltonian. Apply the same comparison to $\hat Z_a$, using `transform(a.Z, sw)` for the second-order dressed operator.

```@example example-dispersive
S = Float64.(operator_matrix(sw.generator, basis))
W = exp(-S)
H = operator_matrix(H0 + g*V, basis)
effective = operator_matrix(sw.effective_hamiltonian, basis)
dressed_Z = operator_matrix(transform(a.Z, sw), basis)

@assert operator_matrix(frame_transform(H0, V, sw), basis) == effective # hide
@assert isapprox(W' * H * W, effective; atol=g^3, rtol=0) # hide
@assert isapprox(W' * operator_matrix(a.Z, basis) * W, dressed_Z; atol=g^3, rtol=0) # hide
dressed_Z
```

Look at the middle two rows and columns. The dressed operator has off-diagonal entries because the change of frame mixes the two exchanging states. The matrix checks use an absolute tolerance $g^3$ at this small coupling. They compare with conjugation by the calculated generator.

## Predict the next correction

The middle eigenvalues of the original Hamiltonian are $\pm\sqrt{4+g^2}$. Expanding the positive one gives $2+g^2/4-g^4/64$. Predict which middle diagonal entry gets a positive fourth-order correction, then check the sign.

```@example example-dispersive
fourth = schrieffer_wolff(H0, V; basis, parameter=g, order=4)
quartic = operator_matrix(fourth.hamiltonian_coefficients[5], basis)
@assert quartic == Diagonal([0, -1//64, 1//64, 0]) # hide
quartic
```

The entry for the negative-energy level gets the positive fourth-order correction. Near zero detuning the virtual-transition denominator vanishes and the two states should be treated together as one block. The [retained exchange example](exchange.md) shows how a charge can choose the terms that remain in the effective Hamiltonian.
