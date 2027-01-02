# Hilbert space quantum mechanics

**First milestone.** Starting with a normalized ket, express
unitary evolution followed by a yes/no measurement. Recover a symbolic
probability without choosing a basis. This works on any complex Hilbert
space with bounded operators, including infinite-dimensional spaces.

## Core operations for the first calculation

The [Hilbert space classification](../core/interface.md) selects the
pairing and checks completeness for its induced metric. The calculation
uses [linear map spaces](../core/algebra/hom.md) for its operators,
[composition](../core/maps/composition.md) for their ordered products
and [local relations](../core/relations.md) for assumptions that hold
within a single calculation.

| Order | Core mathematics | First check |
| --- | --- | --- |
| 1 | [Inner products, conjugation, induced norm and metric](../core/algebra/inner_products.md) | Scaling the first slot by $a$ extracts $\overline a$. |
| 2 | [Completeness and Hilbert spaces](../core/algebra/hilbert_spaces.md) | A declaration of completeness for an unrelated metric is insufficient. |
| 3 | [Bounded linear maps between Hilbert spaces](../core/algebra/bounded_maps.md) | Composition and finite linear combinations preserve boundedness when defined. |
| 4 | [Dual spaces, Riesz correspondence and adjoints](../core/algebra/duals_and_adjoints.md) | For bounded maps, $(BA)^\dagger=A^\dagger B^\dagger$ and $(aA)^\dagger=\overline a A^\dagger$. |
| 5 | [Unitaries, orthogonal projections and positivity](../core/algebra/operator_properties.md) | $U^\dagger U=UU^\dagger=I$ and $P=P^\dagger=P^2$. |

Use the physics convention, linear in the second slot. For $A:H\to K$,
the adjoint $A^\dagger:K\to H$ satisfies

$$
\langle y,Ax\rangle_K=\langle A^\dagger y,x\rangle_H.
$$

Ordinary linear algebra needs only compatible domains. A bounded
operator between Hilbert spaces has an everywhere-defined bounded
adjoint. For a densely defined unbounded operator the adjoint has its
own domain, and the product adjoint equality above cannot be assumed.

The continuous dual consists of bounded complex-linear functionals.
Riesz identifies $v$ with $x\mapsto\langle v,x\rangle$ conjugate-linearly.
The core can use these laws directly for Hilbert spaces. It need not
construct limits or prove completeness to apply them.

## Where the quantum layer begins

Keep the [original expression design](formalisms.md) with the formalism
as the only type parameter. An atom has `.method = identity` and
`.arguments = (value,)`. Quantum sums and products use
[flat ordered operands](formalisms.md#associative-quantum-expressions).
The formalism interprets each complete product using core operations.

| Canonical expression | Core interpretation |
| --- | --- |
| Ket for $v\in H$ | $\psi:\mathbb C\to H$, with $\psi(z)=zv$ |
| Bra for $v$ | $\psi^\dagger:H\to\mathbb C$, with $\psi^\dagger(x)=\langle v,x\rangle$ |
| Operator action $U\psi$ | $U\circ\psi:\mathbb C\to H$ |
| Overlap $\phi^\dagger\psi$ | $(\phi^\dagger\circ\psi)(1)\in\mathbb C$ |
| Outer product $\psi\phi^\dagger$ | $\psi\circ\phi^\dagger:H\to H$ |

**Decision.** The map's distinguished [quantum function space](formalisms.md)
records its role. The canonical layer defines `Kets(H)`, `Bras(H)` and
`Operators(H)` and interprets products using those roles. This works even
for $H=\mathbb C$, where all three underlying map spaces coincide.

For the first example, use `QExpr{CanonicalQuantumMechanics}` throughout.
Scalars supply coefficients. Keep products as compositions until the
whole expression calls for a scalar. In particular, converting an inner
pair to a scalar during parsing should never change the meaning of a
longer product. Mixed formalisms can wait.

## First calculation

Start with a [normalized ket](formalisms.md#normalized-kets) $\psi$ and
a unitary $U$ on $H$. Both are isometries, so the [composition rule](../core/maps/composition_properties.md)
establishes normalization of the evolved ket $U\circ\psi$.

$$
(U\circ\psi)^\dagger(U\circ\psi)
=\psi^\dagger U^\dagger U\psi=\psi^\dagger\psi=I_{\mathbb C}.
$$

Write $v=\psi(1)$. Evolution gives the unit vector $Uv$. To ask whether
the system lies in a chosen closed subspace, let $P$ be the orthogonal
projection onto it. The Born rule assigns the yes outcome probability

$$
p=\langle\psi|U^\dagger P U|\psi\rangle.
$$

Every grouping gives the same five factors
`(adjoint(ψ), adjoint(U), P, U, ψ)`. The full chain starts and ends
at the tensor unit. The two paths below agree by the adjoint and
projection laws.

$$
\begin{CD}
\mathbb C @>{P\circ U\circ\psi}>> H \\
@V{U\circ\psi}VV @VV{(P\circ U\circ\psi)^\dagger}V \\
H @>>{\psi^\dagger\circ U^\dagger\circ P}> \mathbb C
\end{CD}
$$

Each path gives a map $\mathbb C\to\mathbb C$. Evaluating at $1$ gives

$$
p=(\psi^\dagger\circ U^\dagger\circ P\circ U\circ\psi)(1)
=\langle Uv,P Uv\rangle=\|P Uv\|^2.
$$

The final equality uses $P^\dagger P=P$. The projected vector can have
norm less than one. Normalizing it here would lose the probability.

| Check | Expected result |
| --- | --- |
| $P=I$ | $\|Uv\|^2=1$ |
| $P=0$ | $\|0\|^2=0$ |
| Complement $I-P$ | $\langle Uv,(I-P)Uv\rangle=1-p$, so $0\le p\le 1$ by nonnegativity of both squared norms |
| Global phase $v\mapsto e^{i\theta}v$ for real $\theta$ | The bra and ket supply opposite phases, leaving $p$ unchanged. |
| Substitute $A=I/2$ | $\langle Uv,A Uv\rangle=1/2$ but $\|A Uv\|^2=1/4$. Reject the projection rewrite. |

Keep phase-related kets structurally distinct so that relative phases
survive superposition.

The [symbolic measurement notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/symbolic_measurements.ipynb)
uses `measurement(ψ, U, P)` to inspect the chain and its two outcomes.
The [qubit notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/qubit_measurement.ipynb) projects
$\tfrac35 e_1 + \tfrac45 e_2$ onto $e_1$. The retained amplitude is
$3/5$, so the probability is $9/25$ and the complement is $16/25$.

## Joint quantum measurements

The single-system checks extend to joint `QExpr`s. Use the `Transmon`
declaration from the [two-transmon example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/two_transmons.ipynb)
to calculate a tensor inner product.

~~~julia
q1, q2 = Transmon(:q1), Transmon(:q2)
a = q1.charge(0) * q2.charge(0)
b = q1.charge(1) * q2.charge(1)
ψ = a + b
ϕ = a + im * b

simplify(a' * b)                 # 0
simplify(ψ' * ψ)                 # 2
simplify(ϕ' * ψ)                 # 1 - im
simplify(ψ' * q1.N * q2.N * ψ)   # 1
~~~

For two product kets, the existing simplifier groups the factors by
system and multiplies the local overlaps. For sums it distributes first.
Writing $\psi=\sum_i c_i a_i$ and $\phi=\sum_j d_j b_j$ with product
kets on the same systems gives

$$
\langle\phi,\psi\rangle =
\sum_{j,i}\overline{d_j}c_i
\prod_s \langle b_{j,s},a_{i,s}\rangle.
$$

Keep every cross term until a local rule or relation evaluates it.
This covers entangled superpositions without factoring the whole state.
The [symbolic endpoints](../core/constructions/tensor_products.md#5-symbolic-endpoints)
identify each system independently of insertion order. An operator can
act on a subset of the ket's systems. The other systems contribute their
ordinary overlaps. Preserve factor order within each system.

For a finite sum of concrete basis products, the
[scalar contraction routine](../../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl)
groups each term by system, applies the local actions and multiplies
the resulting overlaps. Each instance of an `@algebra` declaration
supplies its own basis actions and overlap rules. When the Hilbert
pairing is unambiguous, the basis family also reuses its ket space
and map signature. The routine checks the actual labels and can apply
a matching action directly without building a composite map. It
reuses local results only within that call.
Scoped assumptions, unresolved overlaps and unsupported rules go
through the general simplifier. The [benchmark](../../benchmark/joint_measurement.jl)
times the four scalar calculations in the Bell state notebook.

### Short wrappers

The wrappers use the same products for one system and several systems.
The two-argument `expectation` omits evolution.

~~~julia
squared_norm(ψ)        = simplify(ψ' * ψ)
expectation(ψ, A)      = simplify(ψ' * A * ψ)
expectation(ψ, U, A)   = simplify(ψ' * U' * A * U * ψ)
~~~

These definitions show the arithmetic. Forward supplied relations and
reuse expression roles and endpoints to check for a ket and a closed
scalar path. Keep the input scale. Any missing reduction belongs in
`simplify` so the explicit product and the wrapper always agree.

`measurement(ψ, U, P)` checks normalization, unitarity, orthogonal
projection and domains through shared property queries. For example,
independent unitaries compose to a unitary, while their sum requires
its own proof. Unresolved overlaps stay symbolic. Measurement requires
evidence for all four checks.

| Result fields | Meaning |
| --- | --- |
| `probability`, `complement` | The expectation of `P` after evolution and its complement |
| `projected`, `complementary_projected` | The two kets before renormalization |
| `squared_norm`, `complementary_squared_norm` | The two probabilities expressed as projected norms |
| `expression`, `relations` | The original product and the facts established in this calculation |

Keep `generate_map` available for explicit inspection. Symbolic
calculations require no joint state map, new tensor operation or
[Hilbert completion](../core/constructions/tensor_products.md#4-inner-products-and-completion).

### Bell state acceptance example

The [Bell state notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/joint_measurement.ipynb) uses
two qubits with $Z|0\rangle=|0\rangle$ and $Z|1\rangle=-|1\rangle$.
Take $\Psi=(|0,0\rangle+|1,1\rangle)/\sqrt{2}$. For exact arithmetic
the common coefficient `1//2 + (1//2)*im` gives the same state up to
a global phase. With identity evolution, verify

$$
\|\Psi\|^2=1,\qquad
\langle Z_1\rangle=0,\qquad
\langle Z_1 Z_2\rangle=1.
$$

Project just the first qubit onto $|0\rangle$. The retained ket is
$|0,0\rangle/\sqrt{2}$ up to the same phase. Its squared norm and the
complementary outcome probability are each $1/2$. Repeat after swapping
the construction order of the two systems. The
[implementation checklist](../implementation.md#joint-quantum-measurements)
covers the negative cases and regression tests.

## Beyond this calculation

The [next milestones](roadmap.md) give the order, finite examples,
and acceptance tests for these branches. Start with
[state families and finite representations](state_families.md).

| Goal | Additional machinery |
| --- | --- |
| Explicit Hilbert tensor spaces and maps | [Induced pairing, completion and bounded extensions](../core/constructions/tensor_products.md#4-inner-products-and-completion) |
| Mixed states and subsystems | Positive trace-class operators, trace and partial trace |
| General measurements | Effects, POVMs and instruments for state updates |
| Derive evolution from a Hamiltonian | Time-dependent maps, differentiation and propagators |
| Position, momentum and oscillator observables | Dense domains, self-adjointness, spectral measures and functional calculus |
| Identical particles | Hilbert direct sums, symmetric and antisymmetric tensor powers, Fock space |

The bundle description becomes useful when the Hilbert space varies
over time or parameters. For a fixed $H$, the first calculation needs
only the maps above. Neither a choice of quantization nor a Fock space
is required to start.

[Back to the overview](../00_overview.md)
