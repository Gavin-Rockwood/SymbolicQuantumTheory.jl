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

The [symbolic measurement notebook](../../examples/symbolic_measurements.ipynb)
uses `measurement(ψ, U, P)` to inspect the chain and its two outcomes.
The [qubit notebook](../../examples/qubit_measurement.ipynb) projects
$\tfrac35 e_1 + \tfrac45 e_2$ onto $e_1$. The retained amplitude is
$3/5$, so the probability is $9/25$ and the complement is $16/25$.

## Beyond this calculation

| Goal | Additional machinery |
| --- | --- |
| Composite systems and entanglement | Hilbert tensor products, factor maps and permutations |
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
