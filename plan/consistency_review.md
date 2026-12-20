# Step 8 — Consistency review

The same map can be an arrow in a composition and a point in a function
space. The examples below check what survives when we switch roles.
The decisions below cover primitive identity, evaluation, simplification
and composition for the initial backend.

## 1. Which declarations name the same map?

Consider two declarations of $T:\mathbb C\to\mathbb C$. One places $T$
in the space of all functions, the other in the space of complex-linear
maps. The endpoints agree. Only the second declaration guarantees

$$
T(iz)=iT(z).
$$

Complex conjugation is an admissible choice for the first declaration
and violates this equation at $z=1$. If a rewrite matches on name and
endpoints alone, it can silently import linearity from the second declaration.

**Decision.** Identify a [primitive map](core/maps/maps.md) by its name,
distinguished function space, signature and set of declared properties, including
the field when relevant. Declaring $A$ unitary and separately declaring
$A$ Hermitian in the same space produces two distinct symbols. To name
one operator with both guarantees, declare both properties together.
Separate declarations can still be equated explicitly. To use an existing
linear map as an ordinary function, use its membership in the larger
space without redeclaring it.

## 2. What should simplification preserve?

Let $L=\mathrm{Hom}_{\mathbb F}(V,W)$, $P=\mathrm{Maps}(V,W)$ and
$T\in L$. The inclusion $j$ views each linear map as a function.

$$
\begin{CD}
L @>{\mathrm{id}_L}>> L \\
@V{j}VV @VV{j}V \\
P @>>{\mathrm{id}_P}> P
\end{CD}
$$

**Decision.** [Identity evaluation](core/maps/function_spaces.md)
returns $T$ directly. Its distinguished space stays $L$ throughout,
even though $\mathrm{id}_P$ has codomain $P$.

**Decision for general rewrites.** Require membership in the original
result space and preserve domain conditions and established properties.
For example, [naming a unitary product](core/relations.md) preserves
unitarity. Substituting an independently declared symbol by equality
returns the rewritten expression and extended local relations. The
symbol's structural identity and original declarations stay intact. In the reverse
direction, an arbitrary element of $P$ cannot replace a member of $L$
without evidence of linearity.

## 3. When does a construction give a specialized map?

For [linear maps](core/algebra/hom.md) $T:V\to W$ and $U:W\to Z$
over the same field, closure gives
$U\circ T\in\mathrm{Hom}_{\mathbb F}(V,Z)$. By the
[identity rule](core/maps/composition.md), both $\mathrm{id}_W\circ T$
and $T\circ\mathrm{id}_V$ keep the space and declarations of $T$
before simplification. Each simplifies to $T$.

For [sections](core/geometry/sections.md) $s,t$ of a vector bundle
$\pi:E\to M$, let $a$ be continuous fiberwise addition and $p$ the
common base projection. Both paths from $M$ to $E$ give the sum.

$$
\begin{CD}
M @>{\langle s,t\rangle_M}>> E\times_M E \\
@V{s+t}VV @VV{a}V \\
E @>>{\mathrm{id}_E}> E
\end{CD}
$$

The pairing exists because $\pi\circ s=\pi\circ t=\mathrm{id}_M$.
Continuity and the following calculation put the sum in $\Gamma(E)$.

$$
\pi\circ(s+t)=\pi\circ a\circ\langle s,t\rangle_M
=p\circ\langle s,t\rangle_M=\mathrm{id}_M.
$$

A useful counterexample is $s\circ f$ for $f:M\to M$ with
$f\ne\mathrm{id}_M$. Its endpoints are correct, but
$\pi\circ s\circ f=f$, so it fails the section law.

**Decision.** Constructors choose their result spaces. Ordinary composition
defaults to a map space, compatible linear map spaces give a linear map
space, and section addition returns a section. Composition also carries
over [listed shared properties](core/maps/composition_properties.md).
General deductions from local relations are deferred.

## 4. Does the quantum layer need new composition laws?

For a [complex-linear operator](quantum/formalisms.md) $A$ defined on
all of $\mathcal H$ and a ket $\psi:\mathbb C\to\mathcal H$, the composite
is bounded because its domain is one-dimensional. No boundedness check
on $A$ is needed. The canonical operator–ket product assigns
the result to `Kets(H)`. Evaluation at $1$ recovers the vector.

$$
(A\circ\psi)(1)=A(\psi(1)),\qquad
(\phi^\dagger\circ\psi)(1)=\langle\phi(1),\psi(1)\rangle.
$$

The second composite is a linear endomorphism of $\mathbb C$. Its value
at $1$ is the corresponding scalar. Both examples use ordinary composition.

For an operator $A:D(A)\to\mathcal H$, the same expression requires a
map $\widetilde\psi:\mathbb C\to D(A)$ with
$i\circ\widetilde\psi=\psi$, where $i:D(A)\hookrightarrow\mathcal H$.
For a linear domain it suffices to establish $\psi(1)\in D(A)$.
Until then the [domain check](core/domains.md) remains unresolved.

[Back to the overview](00_overview.md)
