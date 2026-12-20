# Fiber bundles

In the [trajectory example](../constructions/products.md), the projection
$\pi:T\times Q\to T$ gives a copy of the configuration space $Q$ at
every time. A fiber bundle keeps this product description locally while
allowing the descriptions on different regions to fit together in
nontrivial ways.

## What “local” requires

The bare [space](../spaces.md) carries no notion of neighborhood.
For this definition we work with **topological spaces** and continuous
maps. A topology specifies open subsets, including the empty set and
the whole space, closed under arbitrary unions and finite intersections.
A map is continuous if the preimage of every open set is open.
An isomorphism here is a homeomorphism, a continuous map with a
continuous inverse.

## Bundle data

| Symbol | Role |
| --- | --- |
| $M$ | Base space |
| $E$ | Total space |
| $\pi:E\to M$ | Continuous surjection called the bundle projection |
| $F$ | Typical fiber, the space used in the local product descriptions |
| $E_m=\pi^{-1}(\{m\})$ | Actual fiber over $m\in M$, with the topology inherited from $E$ |

The extra condition that makes $\pi$ a **fiber bundle** with typical
fiber $F$ is local triviality. To state it, we first restrict the
projection to a region of the base.

## Restriction and local triviality

For an open subset $U$ of $M$, let $i_U:U\to M$ be its inclusion.
The [pullback](../constructions/pullbacks.md) along $i_U$ gives the restricted bundle
space $E_U=U\times_M E$. We can identify it with $\pi^{-1}(U)$.

$$
\begin{CD}
E_U @>{j_U}>> E \\
@V{\pi_U}VV @VV{\pi}V \\
U @>>{i_U}> M
\end{CD}
$$

Here $j_U$ retains the point of $E$ and $\pi_U$ gives its base point
in $U$. The square commutes by construction.

$$
\pi\circ j_U=i_U\circ\pi_U.
$$

**Local triviality** means that every $m\in M$ lies in some open $U$
admitting a homeomorphism $\Phi_U:E_U\to U\times F$ that preserves
the base point. Such a map is a **local trivialization**.

$$
\begin{CD}
E_U @>{\Phi_U}>> U\times F \\
@V{\pi_U}VV @VV{\mathrm{pr}_U}V \\
U @>>{\mathrm{id}_U}> U
\end{CD}
$$

$$
\mathrm{pr}_U\circ\Phi_U=\pi_U.
$$

The map $\mathrm{pr}_U$ projects onto the entire $U$ factor. The equation
forces $\Phi_U$ to send the fiber over $m$ onto $\{m\}\times F$.
Thus each $E_m$ is isomorphic to $F$. The choice of trivialization
determines the identification.

## Changing fiber coordinates

On an overlap $U\cap V$, restrict both trivializations to the overlap.
The transition from $U$ coordinates to $V$ coordinates fixes the base
point and changes only the fiber coordinate.

$$
\begin{array}{ccc}
(U\cap V)\times F & \xrightarrow{\;\Phi_V\circ\Phi_U^{-1}\;} & (U\cap V)\times F \\
(m,u) & \mapsto & (m,g_{VU}(m)(u))
\end{array}
$$

For each $m$, the map $g_{VU}(m):F\to F$ is a homeomorphism.
On a triple overlap, changing coordinates through $V$ must agree with
changing directly from $U$ to $W$. This is the **cocycle condition**.

$$
g_{WV}(m)\circ g_{VU}(m)=g_{WU}(m).
$$

## Two examples

**Time and configuration.** A bundle is trivial if a single
trivialization works over the whole base. For $E=T\times Q$ with
$\pi(t,q)=t$, the identity on $T\times Q$ already provides one.
Each fiber $E_t=\{t\}\times Q$ is identified with $Q$ by projection.

**Möbius strip.** Start with $[0,1]\times[-1,1]$ and identify
$(0,u)$ with $(1,-u)$. Project onto the circle obtained by identifying
the endpoints of $[0,1]$. Each sufficiently short open arc admits a
product description with fiber $[-1,1]$. The identification reverses
the interval coordinate at the seam. There is no global trivialization.
The strip has one boundary component, whereas the product cylinder
has two.

## Symbolic consequences

- Keep the projection as a map with its original domain and codomain.
  Record the typical fiber and the local triviality assumption when
  declaring a bundle symbolically.
- A bundle declaration guarantees that local trivializations exist.
  Computing a fiber coordinate requires a chosen trivialization whose
  region contains the base point.
- Retain the actual fiber as a pullback. Replacing it by the typical
  fiber requires an identification. Replacing the entire total space
  by $M\times F$ requires a global trivialization.

The next question is how to choose a point in each fiber continuously.

[Back to the overview](../../00_overview.md)
