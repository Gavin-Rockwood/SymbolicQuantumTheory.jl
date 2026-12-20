# Function spaces and evaluation

For sets $X,Y$, the space $\mathrm{Maps}(X,Y)$ contains all functions
from $X$ to $Y$. Its construction uses `.method = Maps` and
`.arguments = (X, Y)`. The order determines the endpoints of its members.

$$
\begin{array}{ccc}
X & \xrightarrow{\;f\;} & Y \\
x & \mapsto & f(x)
\end{array}
\qquad f\in\mathrm{Maps}(X,Y).
$$

`Maps(X, Y)` produces a `Space{MapSpace}`. A function space supplies
the source and target of its members through `AbstractFunctionSpace`.
These endpoints can be specified before any member map exists.
Specializations supply the same information and their membership conditions.

Every map stores a distinguished function space in `.space`. Declaring
only $f:X\to Y$ selects $\mathrm{Maps}(X,Y)$ by default. The accessors
`f.domain` and `f.codomain` read the source and target specified by that
construction. For example, the section space $\Gamma(E)$ is constructed
from $\pi:E\to M$, so its members have domain $M$ and codomain $E$.

Each space guarantees its defining conditions for declared members.
When checking [membership](../spaces.md) of an existing
map in a different space, those same conditions become requirements.

| Space | Member | Additional requirement |
| --- | --- | --- |
| $\mathrm{Maps}(X,Y)$ | $f:X\to Y$ | None |
| $\mathrm{Hom}_{\mathbb{F}}(V,W)$ | $L:V\to W$ | Linearity over $\mathbb{F}$ |
| $\Gamma(E)$ for $\pi:E\to M$ | $s:M\to E$ | Continuity and $\pi\circ s=\mathrm{id}_M$ |

The [linear map space](../algebra/hom.md) and [section space](../geometry/sections.md)
supply these additional conditions in their respective branches.

## Evaluation as a map

At the level of sets, evaluation takes a function and an argument together.

$$
\begin{array}{ccc}
\mathrm{Maps}(X,Y)\times X & \xrightarrow{\;\mathrm{ev}_{X,Y}\;} & Y \\
(f,x) & \mapsto & f(x)
\end{array}
$$

## Evaluation determines the result space

By default, for a symbolic evaluation $F(x)$, retain the operation and operands
`(F, x)`. The result's `.space` is `F.codomain`. A function space
produces a `Map`. An ordinary value space produces a `Point`.

**Identity evaluation.** Suppose `x.space` is $X$ and $X\subseteq P$.
Once membership in $P$ is established, $\mathrm{id}_P(x)$ returns $x$
directly, preserving $X$ without a simplification pass. The identity
itself still has codomain $P$. This rule also applies when $x$ is a map.

For a [Cartesian product domain](../constructions/products.md), a call
such as `F(x, y)` evaluates once on the point $(x,y)$. The call
`F(x)(y)` requires two evaluations, the first yielding a map.

For $F:X\to\mathrm{Maps}(Y,Z)$, evaluation at $x$ leaves us with
a map that can be evaluated again.

$$
\begin{array}{ccc}
X & \xrightarrow{\;F\;} & \mathrm{Maps}(Y,Z) \\
x & \mapsto & F(x) \\
Y & \xrightarrow{\;F(x)\;} & Z \\
y & \mapsto & F(x)(y)
\end{array}
$$

See [the time-dependent operator example](../algebra/hom.md) for the linear case.

The same rule works for a scalar-valued functional on a space of maps.
An [action](../geometry/sections.md) $S$ accepts an admissible section $s$ and
returns a scalar $S(s)$. The map-valued input alone never triggers
[composition](composition.md).

Read guarantees from the result's function space when queried. Keep
[explicit declarations](../interface.md) in `.properties` without
copying the space's requirements into every member.

[Back to the overview](../../00_overview.md)
