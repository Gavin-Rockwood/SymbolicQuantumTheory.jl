# Quantum expressions and algebras

[Documentation home](../README.md)

A ket represents a state and `ψ'` gives its bra. A product of a bra and a ket on the same system is an overlap. A ket followed by a bra on that system gives an outer product, which acts as an operator. `ket(:ψ, H)` constructs a general ket on a Hilbert space `H`.

## Declare an algebra

Use `@algebra` to bind operators, allowed state labels, and actions to one system. An `@eigen` rule gives the scalar in an eigenvalue equation. An `@action` rule gives the resulting state or expression. Use `@observable` to declare a self-adjoint operator and `@unitary` to declare a unitary operator.

```julia
using SymbolicQuantumTheory

@algebra Charge begin
    @operator N
    @unitary S
    @derived jump = (S + S') / 2
    @basis charge(n ∈ ℤ) begin
        @eigen N => n
        @action S => charge(n + 1)
    end
end

@assert simplify(Charge.N * Charge.charge(-2)) == -2 * Charge.charge(-2)
@assert simplify(Charge.S' * Charge.charge(-2)) == Charge.charge(-3)
@assert simplify(Charge.charge(3)' * Charge.jump * Charge.charge(2)) == 1 // 2
```

Operators and families are accessed through their algebra. Calling `Charge(:q1)` instantiates the declaration on a named system with its own operators, families, and rules.

## Choose a state family

| Declaration | What it supplies |
| --- | --- |
| `@family` | A ket for each admissible tuple of labels |
| `@eigenfamily` | Nonzero eigenkets with at least one eigenvalue law |
| `@basis` | An orthonormal family whose closed span is the chosen space |

Labels may depend on earlier labels. Use `@normalized` or `@orthonormal` to add the corresponding property to a general or spectral family. For a basis, `ket(0, Qubit; basis=:z)` and `Qubit.z(0)` select the same member. Two families on the same space can share labels and still produce distinct kets. The [basis change guide](representations.md) declares two bases together.

Eigenstates of a self-adjoint operator at provably distinct eigenvalues are orthogonal. Equal eigenvalues leave the overlap to additional evidence.

```julia
@algebra Spectrum begin
    @observable A
    @eigenfamily level(energy ∈ 1:2, branch ∈ 0:1) begin
        @eigen A => energy
    end
end

ψ, ϕ = Spectrum.level(1, 0), Spectrum.level(1, 1)
χ = Spectrum.level(2, 0)
@assert simplify(Spectrum.A * χ) == 2 * χ
@assert simplify(ψ' * χ) == 0
@assert !(simplify(ψ' * ϕ) isa Number)
```

## Independent systems and generated maps

On one system, operator products compose from right to left. On independent systems they act in independent factors. The product of kets on independent systems is a joint ket. `generate_map` constructs the matching core map and `ket_vector` evaluates a ket at scalar one.

```julia
q1, q2 = Charge(:q1), Charge(:q2)
ψ_joint = q1.charge(2) * q2.charge(3)
number_product = q1.N * q2.N
@assert simplify(number_product * ψ_joint) == 6 * ψ_joint

joint_map = generate_map(number_product)
joint_vector = ket_vector(ψ_joint)
```

Use `V ⊗ W` for a positional tensor space or `indexed_tensor(:left => V, :right => W)` to identify the factors by label.

- [Local algebra actions](../../examples/algebra_simplification.ipynb) applies declared rules inside scalar and joint expressions.
- [Angular momentum](../../examples/angular_momentum.ipynb) uses dependent labels and tests ladder endpoints.
- [Tensor actions](../../examples/tensor_actions.ipynb) and [map generation](../../examples/generate_map.ipynb) compare flat quantum products with explicit core maps.

Next, calculate [measurement probabilities](measurements.md).
