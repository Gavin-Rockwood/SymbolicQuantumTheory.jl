# Bounded linear maps

Let $H,K$ be [Hilbert spaces](hilbert_spaces.md) over the same field
$\mathbb F$, with their induced norms. A linear map $T:H\to K$ is
**bounded** if there is a finite real $M\ge 0$ such that

$$
\|Tx\|_K\le M\|x\|_H\qquad\text{for every }x\in H.
$$

The same constant must work for all inputs. The identity is bounded
with $M=1$ even though its range can contain arbitrarily large vectors.
For linear maps, boundedness is equivalent to continuity in the norm
topologies. Neither direction requires completeness.

## A property and a space

Boundedness is a property of a linear map relative to the chosen norms.
The bounded linear maps also form a distinguished function space.

$$
\mathcal B_{\mathbb F}(H,K)
\subseteq\mathrm{Hom}_{\mathbb F}(H,K)
\subseteq\mathrm{Maps}(H,K).
$$

Use the existing [linear map space](hom.md)
with the additional membership requirement of boundedness. A member
declared in $\mathcal B(H,K)$ has this guarantee even when its own
declarations are empty. Establishing boundedness for an existing member
of $\mathrm{Hom}(H,K)$ leaves its distinguished space unchanged.

| Declaration | Guarantee for the selected norms |
| --- | --- |
| `Bounded()` | Some finite bound exists. |
| `Bounded(M)` | The specified finite $M\ge 0$ is an upper bound. |

Either declaration satisfies a boundedness check. The second gives
$\|T\|_{\mathrm{op}}\le M$, with no claim of equality. Omission
leaves boundedness open unless other evidence settles it. Neither
declaration is required for ordinary linear map algebra.

| Evidence for a linear map | Boundedness check |
| --- | --- |
| Declared bounded or supplied with a valid finite bound | Established |
| Continuous in the selected norm topologies | Established |
| Finite-dimensional domain | Established, even if the codomain is infinite-dimensional |
| Finite-dimensional codomain alone | Unresolved in general |

The finite-domain rule follows by expanding in a finite orthonormal
basis and applying Cauchy–Schwarz. For example, every ket
$\psi:\mathbb C\to H$ satisfies $\|\psi(z)\|=|z|\|\psi(1)\|$.
A linear functional $H\to\mathbb C$ on an infinite-dimensional $H$
needs separate evidence. Pairing with a fixed vector supplies it.

## Operator norm and closure

The operator norm is the least valid bound. Using the closed unit ball
also covers the zero space.

$$
\|T\|_{\mathrm{op}}=\sup_{\|x\|_H\le 1}\|Tx\|_K.
$$

For $T\in\mathcal B(H,K)$ and $S\in\mathcal B(K,L)$, the top path
is the composite. The bottom path gives a bound for each input.

$$
\begin{array}{ccccc}
H & \xrightarrow{T} & K & \xrightarrow{S} & L\\
x & \mapsto & Tx & \mapsto & S(Tx)\\
\|S\|_{\mathrm{op}}\|T\|_{\mathrm{op}}\|x\|_H
& \ge & \|S\|_{\mathrm{op}}\|Tx\|_K & \ge & \|S(Tx)\|_L
\end{array}
$$

Thus $S\circ T\in\mathcal B(H,L)$. For parallel maps
$T,U\in\mathcal B(H,K)$ and scalars $a,b$, the triangle inequality
also gives

$$
\|aT+bU\|_{\mathrm{op}}
\le |a|\|T\|_{\mathrm{op}}+|b|\|U\|_{\mathrm{op}}.
$$

Constructing either result needs no numerical norm calculation. If
the operands have known bounds, combine them as upper bounds. They
need not be optimal. For example, $T-T$ has norm zero.

With this norm $\mathcal B(H,K)$ is a Banach space. Its operator norm
need not come from an inner product. The Hilbert space classification
of the endpoints therefore does not pass to the operator space.

## Boundary case — the number operator

On $H=\ell^2(\mathbb N_0)$ define

$$
D(N)=\left\{x\in H:\sum_{n=0}^{\infty}n^2|x_n|^2<\infty\right\},
\qquad N:D(N)\to H,\qquad (Nx)_n=nx_n.
$$

Every unit basis vector $e_n$ belongs to $D(N)$, yet $\|Ne_n\|=n$.
No uniform bound works in the inherited norm. The [domain](../domains.md)
must remain explicit. For [formal operator algebra](../../quantum/formalisms.md),
the restriction to finitely supported sequences maps that space into
itself. This restriction and the operator on $D(N)$ have different domains.
A finite truncation gives a different operator on a different space.

[Hilbert space roadmap](../../quantum/hilbert_space_roadmap.md) · [Overview](../../00_overview.md)
