# Vector spaces and linear maps

A vector space combines two of the [algebraic structures](structures.md)
we already have. A field $\mathbb{F}$ supplies the scalars. An abelian
group $V$ supplies vector addition. Scalar multiplication connects them.

## Vector space structure

| Operation | Map | Value |
| --- | --- | --- |
| Vector addition | $a_V:V\times V\to V$ | $a_V(v,w)=v+w$ |
| Scalar multiplication | $\mu_V:\mathbb{F}\times V\to V$ | $\mu_V(\lambda,v)=\lambda v$ |

The following four laws make $V$ a vector space over $\mathbb{F}$.
They hold for all $\lambda,\eta\in\mathbb{F}$ and $v,w\in V$.

| Law | Equation |
| --- | --- |
| Scalar unit | $1_{\mathbb{F}}v=v$ |
| Compatibility with field multiplication | $(\lambda\eta)v=\lambda(\eta v)$ |
| Distributivity over vector addition | $\lambda(v+w)=\lambda v+\lambda w$ |
| Distributivity over scalar addition | $(\lambda+\eta)v=\lambda v+\eta v$ |

For example, let $m_{\mathbb{F}}$ denote multiplication in the field.
The second law equates two [composite maps](../maps/composition.md) with a
common domain.

$$
\mu_V\circ(m_{\mathbb{F}}\times\mathrm{id}_V)
=\mu_V\circ(\mathrm{id}_{\mathbb{F}}\times\mu_V).
$$

Both sides take $(\lambda,\eta,v)$ to a vector. The left side multiplies
the scalars first. The right side applies each scalar in turn.

## Linear maps

Let $V$ and $W$ be vector spaces over the same field $\mathbb{F}$.
A map $T:V\to W$ is **linear over $\mathbb{F}$** when both squares commute.

**Addition**

$$
\begin{CD}
V\times V @>{T\times T}>> W\times W \\
@V{a_V}VV @VV{a_W}V \\
V @>>{T}> W
\end{CD}
$$

$$
T\circ a_V=a_W\circ(T\times T).
$$

**Scalar multiplication**

$$
\begin{CD}
\mathbb{F}\times V @>{\mathrm{id}_{\mathbb{F}}\times T}>> \mathbb{F}\times W \\
@V{\mu_V}VV @VV{\mu_W}V \\
V @>>{T}> W
\end{CD}
$$

$$
T\circ\mu_V=\mu_W\circ(\mathrm{id}_{\mathbb{F}}\times T).
$$

Together these give the familiar rule for a linear combination.

$$
T(\lambda v+\eta w)=\lambda T(v)+\eta T(w).
$$

### Why the field matters

Complex conjugation $C(z)=\overline{z}$ is additive and preserves
multiplication by real scalars. As a map on $\mathbb{C}$ it is
$\mathbb{R}$-linear. Over $\mathbb{C}$, taking $z=1$ gives

$$
C(\mathrm{i})=-\mathrm{i}\ne\mathrm{i}\,C(1).
$$

The same underlying function therefore obeys different simplification
rules depending on the scalar field. Pulling a coefficient through a
map requires linearity over a field containing that coefficient.

For example, let `R = RealField()`, `K = ComplexField()` and
`V = VectorSpace(:V, K)`. A map in `Hom(R, V, V)` can act on a
complex vector such as `im * v`. Its real linearity lets us simplify
`C(2 * v)` to `2 * C(v)`. The expression `C(im * v)` stays unevaluated
unless another rule applies. The scalar is valid in the input vector
space even though it cannot pass through this map by real linearity.

## Vectors as points and as maps

In the category of vector spaces and linear maps, the terminal object is
the zero space. Its unique map into $V$ selects only the zero vector.
An arbitrary [point](../spaces.md) $v$ of $V$ determines a
linear map $\hat{v}:\mathbb{F}\to V$ by scalar multiplication.

$$
\begin{array}{ccccc}
\mathbb{F} & \xrightarrow{\;\hat{v}\;} & V & \xrightarrow{\;T\;} & W \\
\lambda & \mapsto & \lambda v & \mapsto & \lambda T(v)
\end{array}
$$

In particular, $\hat{v}(1)=v$. Conversely, every linear map $L:\mathbb{F}\to V$ is determined by
the vector $L(1)$, since $L(\lambda)=\lambda L(1)$. This explains
precisely how evaluation and composition correspond for linear maps.

$$
T\circ\hat{v}=\widehat{T(v)}.
$$

Here $T(v)$ is a point of $W$, while $T\circ\hat{v}$ is a map from
$\mathbb{F}$ to $W$. Taking $\mathbb{F}=\mathbb{C}$ gives the map
representation of a ket used in the [quantum formalism](../../quantum/formalisms.md).
This construction requires neither a basis nor an inner product.

See [the space of linear maps](hom.md) for pointwise operations and evaluation.

## Toward vector bundles

To give a bundle $\pi:E\to M$ a vector space structure on each fiber,
we must be able to add vectors that lie over the same base point.
The [pullback](../constructions/pullbacks.md) supplies exactly the domain needed
for that operation.

$$
a:E\times_M E\to E,\qquad
\mu:\mathbb{F}\times E\to E.
$$

The [vector bundle note](../geometry/vector_bundles.md) specifies how these operations fit together across
the base and how local changes of fiber coordinates preserve them.

[Back to the overview](../../00_overview.md)
