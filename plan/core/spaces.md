# Spaces, points, and membership

A **space** is an object that can serve as the domain or codomain of a map.
The only datum we need to declare a primitive space is its name.

A primitive `Space` named `X` has `.method = identity` and
`.arguments = (:X,)`. A constructed space will record the operation
that formed it and the objects used in that construction.

## Equality of primitive spaces

Write $S(a)$ for a bare space named $a$ with no declared properties.
The core uses the rule

$$
S(a) = S(b) \iff a = b.
$$

Two independent declarations of the same name refer to the same space.
To distinguish two copies of a space, give them different names. For
example, $Q_1$ and $Q_2$ can describe the configuration spaces of two
identical particles. The labels distinguish the two roles even if an
isomorphism identifies the spaces.

Naming a space $Q$ selects no particular point and specifies no coordinates,
dimension, topology, or linear operations.

## Symbolic points and evaluation

Write `Point(X, :x)` to declare a symbolic point $x\in X$. A point is a
distinct symbolic object whose `.space` field records $X$. Additional
memberships leave this field unchanged. A named point records
its symbol, while a point obtained by evaluation records the map and
the argument that produced it.

A named point's [structural identity](interface.md) includes its name,
distinguished space and declared properties. Repeating `Point(X, :x)`
with no properties gives the same symbol. Declaring a normalized point
with that name and space gives a distinct symbol.

For an ordinary value space $Y$ and $f:X\to Y$, evaluating $f$ at $x$ produces a point $f(x)\in Y$,
even when no formula for $f$ is known. This requires only the point
and the map.

**Function diagram.** The top row gives the domain and codomain. The
lower rows follow two chosen points. The labels alone tell us nothing
about whether their images coincide.

$$
\begin{array}{ccc}
X & \xrightarrow{f} & Y \\
x_1 & \mapsto & f(x_1) \\
x_2 & \mapsto & f(x_2)
\end{array}
$$

### Optional representation by maps

When a terminal object $1$ is available, every space has exactly one
map **to** $1$. A map **from** $1$ to $X$ is called a global element.
In settings where these represent ordinary points, write
$\bar{x}:1\to X$ for the map representing $x$. Evaluation then satisfies

$$
\overline{f(x)}=f\circ\bar{x}:1\to Y.
$$

The bar distinguishes a point from its representing map. We can introduce
a terminal object later without changing how points are declared or evaluated.

## Membership

Both `Point` and `Map` have a distinguished `.space`. Membership is a relation that
can also hold for other mathematical objects. An object can belong to
several spaces without changing its representation.

### What each object records

| Object | Fields | What follows directly |
| --- | --- | --- |
| `Point(X, :x)` | `.space = X` | $x\in X$ |
| Map $f:X\to Y$ with only endpoints declared | `.space = Maps(X, Y)` | $f\in\mathrm{Maps}(X,Y)$ |
| Linear map $L$ declared in a linear map space | `.space = Hom(F, V, W)` | $L:V\to W$ is linear over $\mathbb{F}$ |

A point needs no domain or codomain. Its optional representation by a
map has its own endpoints. A map derives its endpoints
from its [function space](maps/function_spaces.md). Establishing another
membership leaves the original `.space` unchanged.

### Checking membership

The query `belongs(object, space)` checks the object's defining fields,
explicit membership declarations, and the target space's stated
requirements. For example, matching endpoints establish membership in
the space of maps from $V$ to $W$. Membership in
$\mathrm{Hom}_{\mathbb{F}}(V,W)$ additionally requires linearity over
$\mathbb{F}$. Missing evidence leaves membership unresolved. The
[domain checks](domains.md) describe how this affects evaluation.

## Constructed and structured spaces

The name rule settles equality for **bare primitive spaces**. Two cases
require additional information.

1. **Constructed spaces.** [Cartesian products](constructions/products.md) are
   identified by their ordered list of factors, independent of grouping.
   This keeps $X\times Y$
   and $Y\times X$ distinct for distinct factors, with an explicit swap
   map between them.
2. **Structured spaces.** A bare space is a `Space{NoStructure}`.
   [Structured spaces](structures.md) use the same `Space{S}`
   representation with a structure kind or a tuple of kinds. The
   equality rule compares the underlying space, structures with their
   defining data, and declared properties. Independent declaration order
   is irrelevant.

[Back to the overview](../00_overview.md)
