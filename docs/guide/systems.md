# Combine independent systems and inspect the map

Two systems can have the same charge rules and distinct charges. Give each system its own algebra instance, then combine the states and act on them together.

```@example guide-systems
using SymbolicQuantumTheory

@algebra Charge begin
    @operator N :hermitian
    @basis charge(n ∈ ℤ) begin
        @eigen N => n
    end
end

q1, q2 = Charge(:q1), Charge(:q2)
ψ = q1.charge(2) * q2.charge(3)
action = simplify(q1.N * ψ)
@assert action == 2 * ψ # hide
action
```

The first number operator supplies the factor two. The second ket is a spectator and keeps its charge. Acting with both number operators gives a factor of $2\times 3$.

```@example guide-systems
numbers = q1.N * q2.N
both = simplify(numbers * ψ)
@assert both == 6 * ψ # hide
both
```

A ket or bra in an operator application must supply every system on which the operator acts. Supply both factors together, as in `numbers * ψ`. The expression `numbers * q1.charge(2)` raises a dimension mismatch because the second system is missing.

Use `q1.I` for the identity operator on the first system. Products of local identities act as the identity on the combined systems. In a sum, the operands extend to both systems, so `q1.I + q2.I` is twice that joint identity. A scalar added to an operator multiplies the identity on the operator's systems.
Use `qidentity(H)` to obtain the identity directly from an operator expression.

```@example guide-systems
H = q1.N + q2.N + 3
joint_identity = qidentity(H)
@assert joint_identity == q1.I * q2.I # hide
@assert simplify(joint_identity * ψ) == ψ # hide
@assert simplify(q1.I + q2.I) == simplify(2 * joint_identity) # hide
@assert coefficient(H, joint_identity) == 3 # hide
get(coefficients(H), joint_identity, 0)
```

## Project product states and correlated sums

The product `(a0 + a1) * (b0 + b1)` offers two charge choices on each system. The sum `a0 * b0 + a1 * b1` correlates the choices. Project both states onto charge zero on the first system and charge one on the second.

```@example guide-systems
a0, a1 = q1.charge(0), q1.charge(1)
b0, b1 = q2.charge(0), q2.charge(1)
probe = (a0 * b1)'

independent = simplify(probe * (a0 + a1) * (b0 + b1))
correlated = simplify(probe * (a0 * b0 + a1 * b1))
@assert independent == 1 && correlated == 0 # hide
(; independent, correlated)
```

In the independent product, each system supplies its own overlap. In the correlated sum, each summand has an orthogonal factor. Projecting on the first system alone leaves the second ket of the surviving summand.

```@example guide-systems
remaining = simplify(a0' * (a0 * b0 + a1 * b1))
@assert remaining == b0 # hide
remaining
```

## Generate a core map

Choose the result you want before converting an expression.

| Question | Operation |
| --- | --- |
| What kind of expression did I build? | `quantum_role(ψ)` returns `:ket`. |
| Which vector does the ket represent? | `ket_vector(ψ)` returns the underlying point. |
| Which formal map represents the entire expression? | `generate_map(ψ' * ψ)` gives a map from scalars to scalars. |
| What value does a closed path represent? | `interpret(ψ' * ψ)` evaluates the scalar map at one. |

For ordinary quantum calculations, start with `simplify`. For example, the normalization of each local basis state already determines `simplify(ψ' * ψ)`.

Why is the overlap a map on scalars? On a complex Hilbert space $H$, a ket maps a scalar into $H$, and a bra maps a vector back to a scalar. The spaces `Kets(H)` and `Bras(H)` collect those two kinds of maps. Composing them in the opposite order gives an outer product in `Operators(H)`, the space of everywhere-defined linear operators on $H$.

The quantum expression carries the system labels. `generate_map` packages the product as a core map on the corresponding labelled tensor space. To evaluate it on a vector, use `ket_vector` and supply the local algebras to `tensor_rules`.

```@example guide-systems
joint_map = generate_map(numbers)
H1, H2 = q1.space, q2.space
space = indexed_tensor(H1 => H1, H2 => H2)
rules = tensor_rules(space, H1 => q1.core, H2 => q2.core)
result = evaluate(joint_map, ket_vector(ψ), rules)
@assert domain(joint_map) == codomain(joint_map) == space # hide
@assert result == ket_vector(both) # hide
joint_map
```

Change the written order of the two ket factors and predict the result. Each number operator still finds its own system, so the multiplier stays six.

```@example guide-systems
reversed = q2.charge(3) * q1.charge(2)
@assert simplify(numbers * reversed) == both # hide
simplify(numbers * reversed)
```

See [Core tensor factors](../core/tensors.md) for the labels and [core maps](../core/maps.md) for composition. Next, [calculate a measurement](measurements.md) or [apply a local operator to two transmons](../examples/two-transmons.md).

For modes that share one occupation state, see [Boson and fermion modes](many-body.md).
