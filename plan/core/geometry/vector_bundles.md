# Vector bundles

Suppose $v$ and $w$ are vectors attached to points of a base space $M$.
When is their sum defined? A vector bundle gives us addition whenever
both vectors lie over the same point. This one condition determines
the domain of the addition map.

## A vector space in each fiber

We work with [topological fiber bundles](fiber_bundles.md) over $M$
and scalars $\mathbb{F}=\mathbb{R}$ or $\mathbb{C}$. A **vector bundle**
$\pi:E\to M$ has a [vector space](../algebra/vector_spaces.md)
structure on every fiber $E_m$. It admits local trivializations

$$
\Phi_U:E_U\to U\times V,\qquad
v\mapsto(m,\phi_{U,m}(v)),\quad m=\pi(v),
$$

where $V$ is a fixed topological vector space and each
$\phi_{U,m}:E_m\to V$ is a linear homeomorphism. A topological vector
space has continuous addition and scalar multiplication. When $V$ is
finite dimensional, its dimension is the **rank** of the bundle.

The linear trivializations tie the individual vector spaces together.
They let us describe the same operations continuously as $m$ varies.

## Fiberwise operations

The [pullback](../constructions/pullbacks.md) of $\pi$ along itself collects exactly
the pairs of vectors that can be added.

$$
E\times_M E=\{(v,w)\in E\times E\mid\pi(v)=\pi(w)\}.
$$

| Operation | Continuous map | Value over $m$ |
| --- | --- | --- |
| Addition | $a:E\times_M E\to E$ | $v+w\in E_m$ |
| Scalar multiplication | $\mu:\mathbb{F}\times E\to E$ | $\lambda v\in E_m$ |
| Zero section | $z:M\to E$ | $0_m\in E_m$ |

Let $p_1,p_2$ be the pullback projections. The following triangle
expresses the fact that addition preserves the common base point.

$$
\begin{array}{ccc}
& E\times_M E & \\
\pi\circ p_1\,\swarrow & & \searrow\,a \\
M & \xleftarrow{\quad\pi\quad} & E
\end{array}
$$

$$
\pi\circ a=\pi\circ p_1=\pi\circ p_2.
$$

Similarly, $\pi(\lambda v)=\pi(v)$ and $\pi\circ z=\mathrm{id}_M$.
Restricting these operations to a single fiber gives the usual vector
space laws. Each fiber has its own zero vector.

## Why changes of coordinates must be linear

On an overlap $U\cap U'$, the transition map $g_{U'U}(m)$ from the
[bundle construction](fiber_bundles.md) is an invertible linear
map on the typical fiber. Fix $m$ and write $g=g_{U'U}(m)$.
Adding in either set of coordinates gives the same geometric vector
because this square commutes.

$$
\begin{CD}
V\times V @>{g\times g}>> V\times V \\
@V{a_V}VV @VV{a_V}V \\
V @>>{g}> V
\end{CD}
$$

The same reasoning gives $g(\lambda v)=\lambda g(v)$ and $g(0)=0$.
Consequently the local zero vectors always glue to a global section,
even when no single trivialization covers the base.

## Adding sections

Take two [sections](sections.md) $s,t:M\to E$. Their section laws
give $\pi\circ s=\mathrm{id}_M=\pi\circ t$. This is precisely the
compatibility condition for pairing them into the pullback.

$$
\begin{array}{ccccc}
M & \xrightarrow{\;\langle s,t\rangle_M\;} & E\times_M E
& \xrightarrow{\;a\;} & E \\
m & \mapsto & (s(m),t(m)) & \mapsto & s(m)+t(m)
\end{array}
$$

Define $s+t=a\circ\langle s,t\rangle_M$. To check that the sum is a
section, compose it with the projection.

$$
\pi\circ(s+t)
=\pi\circ p_1\circ\langle s,t\rangle_M
=\pi\circ s=\mathrm{id}_M.
$$

With $(\lambda s)(m)=\lambda s(m)$ and zero section $z$, the continuous
sections $\Gamma(E)$ form a vector space over $\mathbb{F}$. We can even
scale by a continuous function $c:M\to\mathbb{F}$ using
$(cs)(m)=c(m)s(m)$. This makes $\Gamma(E)$ a module over the ring of
continuous scalar functions on $M$.

## Example — a twisted real line

Replace the interval fiber in the [Möbius strip](fiber_bundles.md)
by the whole real line. Identify $(0,u)$ with $(1,-u)$ in
$[0,1]\times\mathbb{R}$. The seam acts by the linear map $u\mapsto -u$,
so this defines a real line bundle over the circle. The bounded interval
in the original strip was not closed under scalar multiplication.

A section is represented by a continuous function $q$ satisfying
$q(1)=-q(0)$. The zero section satisfies this condition. Every other
section also vanishes somewhere, since its endpoint values are either
zero or opposite in sign.

## Comparing different fibers

If $v\in E_m$ and $w\in E_n$ with $m\ne n$, the pair $(v,w)$ lies
outside the domain of $a$. A specified linear map $L:E_n\to E_m$
allows us to form $v+L(w)$. The bundle alone supplies no preferred
choice of $L$. This distinction matters when comparing states at
different times or parameter values.

[Back to the overview](../../00_overview.md)
