# Unitaries, orthogonal projections and positivity

These are conditions on existing linear maps. Use complex Hilbert spaces
with specified inner products. The equations below use [adjoints](duals_and_adjoints.md)
on the full spaces. For restricted domains, equality of actions alone
does not establish equality of operators.

## Unitaries

A unitary $U:H\to K$ is a surjective linear isometry. Equivalently,
its adjoint is its two-sided inverse.

$$
U^\dagger U=I_H,\qquad UU^\dagger=I_K.
$$

The first identity preserves inner products. The second guarantees
that every vector in $K$ is reached. Keep the identities separate.
For the unilateral shift $S e_n=e_{n+1}$ on $\ell^2(\mathbb N_0)$,

$$
S^\dagger S=I,\qquad SS^\dagger e_0=0.
$$

The shift preserves norms but misses $e_0$. An isometry declaration
alone permits only the first cancellation.

## Orthogonal projections

An endomorphism $P:H\to H$ is an orthogonal projection when

$$
P^2=P,\qquad P^\dagger=P.
$$

Idempotence means that applying $P$ twice has the same effect as
applying it once. Self-adjointness makes the retained and discarded
parts orthogonal, since $P^\dagger(I-P)=0$.

For a closed subspace $M$ with isometric inclusion $j:M\to H$, the
following square gives the projection onto $M$.

$$
\begin{CD}
H @>{j^\dagger}>> M \\
@V{P}VV @VV{j}V \\
H @>>{I_H}> H
\end{CD}
$$

Here $j^\dagger j=I_M$ while $jj^\dagger=P$. This is the same
one-sided inverse law as for the shift. If $M$ is proper, replacing
$jj^\dagger$ by $I_H$ would erase the projection.

## Positivity

For a self-adjoint $A:H\to H$, write $A\ge 0$ when

$$
\langle x,Ax\rangle\ge 0\qquad\text{for every }x\in H.
$$

Here positive means positive semidefinite. Nonzero vectors may have
zero expectation. For self-adjoint $A,B$, write $A\le B$ when
$B-A\ge 0$.

For a bounded linear map $T:H\to K$, the adjoint law gives

$$
\langle x,T^\dagger T x\rangle=\|Tx\|^2\ge 0.
$$

Both $P$ and $I-P$ are orthogonal projections. Each equals its own
adjoint times itself, so $0\le P\le I$. A positive operator need
not be an orthogonal projection. For example, $I/2$ on a nonzero
space lies between $0$ and $I$ but squares to $I/4$.

## Declaration and query checks

Use [normalized declarations](../interface.md#normalizing-map-declarations)
for the full-space linear maps considered here. Unitarity allows different
source and target Hilbert spaces. An orthogonal projection requires an
endomorphism. Use the same selected inner products throughout each check.

| Available component | Authorized rewrite |
| --- | --- |
| `Isometry()` | $U^\dagger U\to I_H$ |
| `Coisometry()` | $UU^\dagger\to I_K$ |
| `SelfAdjoint()` | $P^\dagger\to P$ |
| `Idempotent()` | $P^2\to P$ |

Check both components independently when querying a classification.
For the shift $S$ above, declaring only `Isometry()` leaves the reverse
cancellation unavailable. For $I/2$ on a nonzero space, self-adjointness
alone cannot justify the projection rewrite.

The [operator identities notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_identities.ipynb)
compares the two cancellations and uses a local equation to replace
a product of unitaries. Pass the relations returned by `substitute` to
`satisfies` to check the replacement under the same assumptions.

## Proposed checks for the symbolic core

Use [named classifications](../interface.md) and a few directed rules.
The core can accept declarations or recognize the following forms
without searching for a proof.

| Known information | Permitted conclusion |
| --- | --- |
| $U$ is unitary | Cancel either adjoint pair to the identity on the correct space. |
| $P$ is self-adjoint and idempotent | Recognize an orthogonal projection and reduce $P^\dagger P$ to $P$. |
| $T$ is bounded and linear | Recognize $T^\dagger T$ as positive. |
| $A$ is positive | Recognize $\langle x,Ax\rangle$ as real and nonnegative. |

Only unitarity among these three is preserved under arbitrary compatible
composition. Two noncommuting orthogonal projections are both positive,
yet their product is not even self-adjoint. The [composition list](../maps/composition_properties.md)
must therefore exclude general propagation of projection and positivity.

[Hilbert space roadmap](../../quantum/hilbert_space_roadmap.md) · [Overview](../../00_overview.md)
