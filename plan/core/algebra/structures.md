# Algebraic structures

The real numbers support both addition and multiplication. Each operation
is a map $\mathbb{R}\times\mathbb{R}\to\mathbb{R}$, yet their identities
are different and only addition gives every real number an inverse.
The domain and codomain tell us where an operation acts. Its laws tell us
what we may deduce.

An **algebraic structure** specifies an underlying space, operations on
that space, and [relations](../relations.md) among the operations. We
start with ordinary sets and maps. If we also require a topology, we
must specify which operations are continuous.

## A binary operation

Write $\mu:G\times G\to G$ for a binary operation. Its input is a
single point of a [product](../constructions/products.md). We abbreviate
$\mu((x,y))$ as $\mu(x,y)$ or $x\cdot y$.

Given three inputs, we can apply $\mu$ twice in either order.

$$
\begin{CD}
G\times G\times G @>{\mu\times\mathrm{id}_G}>> G\times G \\
@V{\mathrm{id}_G\times\mu}VV @VV{\mu}V \\
G\times G @>>{\mu}> G
\end{CD}
$$

The operation is **associative** precisely when this square commutes.

$$
\mu\circ(\mu\times\mathrm{id}_G)
=\mu\circ(\mathrm{id}_G\times\mu).
$$

The upper path gives $(x\cdot y)\cdot z$ and the lower path gives
$x\cdot(y\cdot z)$. Strict associativity of Cartesian products gives
the paths a common domain. Equality of their outputs is a separate law
for $\mu$. For example, subtraction on $\mathbb{R}$ has the same input
and output spaces as addition but fails this law.

## From a semigroup to a group

Each row adds to the preceding structure.

| Structure | Additional data or law |
| --- | --- |
| Semigroup | A space $G$ and an associative binary operation $\mu$ |
| Monoid | A point $e\in G$ satisfying $e\cdot x=x=x\cdot e$ |
| Group | An inverse map $i:G\to G$ satisfying $i(x)\cdot x=e=x\cdot i(x)$ |
| Abelian group | Commutativity, $x\cdot y=y\cdot x$ |

The unit $e$ is a point. Write $c_e:G\to G$ for the constant map
sending every input to $e$. We can now state the unit and inverse laws
entirely as equations between maps from $G$ to $G$.

$$
\mu\circ\langle c_e,\mathrm{id}_G\rangle
=\mathrm{id}_G
=\mu\circ\langle\mathrm{id}_G,c_e\rangle
$$

$$
\mu\circ\langle i,\mathrm{id}_G\rangle
=c_e
=\mu\circ\langle\mathrm{id}_G,i\rangle
$$

Pairing feeds the same input to both maps. For example, the left
inverse law follows the path

$$
\begin{array}{ccccc}
G & \xrightarrow{\;\langle i,\mathrm{id}_G\rangle\;} & G\times G
& \xrightarrow{\;\mu\;} & G \\
x & \mapsto & (i(x),x) & \mapsto & e
\end{array}
$$

Commutativity is the equation $\mu\circ\tau=\mu$, where
$\tau(x,y)=(y,x)$. Without this law, changing factor order can change
the result.

## Maps that preserve operations

A **group homomorphism** $h:G\to H$ is a map making this square commute.

$$
\begin{CD}
G\times G @>{h\times h}>> H\times H \\
@V{\mu_G}VV @VV{\mu_H}V \\
G @>>{h}> H
\end{CD}
$$

$$
h\circ\mu_G=\mu_H\circ(h\times h).
$$

For example, real angles add while complex phases multiply. Let
$U(1)=\{z\in\mathbb{C}\mid |z|=1\}$ and define
$h:\mathbb{R}\to U(1)$ by $h(\theta)=e^{\mathrm{i}\theta}$. The square
commutes because

$$
h(\theta+\phi)=e^{\mathrm{i}\theta}e^{\mathrm{i}\phi}
=h(\theta)h(\phi).
$$

Here $h$ sends the additive identity $0$ to the multiplicative identity
$1$. In general, preservation of the group operation already implies
preservation of the identity and inverses.

## Rings and fields

For the scalar structures used in [vector spaces](vector_spaces.md), take a ring $R$
with a multiplicative identity. Addition makes $R$ an abelian group
with zero $0$. Multiplication makes $R$ a monoid with unit $1$.
The two operations interact through the distributive laws.

$$
x(y+z)=xy+xz,\qquad (x+y)z=xz+yz.
$$

A **field** $\mathbb{F}$ is a commutative ring with $0\ne 1$ whose
nonzero elements form a group under multiplication. The domain of the
reciprocal map matters for symbolic work.

$$
\mathbb{F}^{\times}=\mathbb{F}\setminus\{0\},\qquad
\mathrm{inv}:\mathbb{F}^{\times}\to\mathbb{F}^{\times}.
$$

For a symbolic $a\in\mathbb{F}$, the reduction $a\,a^{-1}=1$ requires
$a\ne 0$. If that condition is unresolved, it must remain visible.

## Toward vector spaces

The next step combines two spaces. A field $\mathbb{F}$ supplies the
scalars and an abelian group $V$ supplies vector addition. A new map
$\mathbb{F}\times V\to V$ describes scalar multiplication. Its compatibility
with the two existing structures will define a vector space.

[Back to the overview](../../00_overview.md)
