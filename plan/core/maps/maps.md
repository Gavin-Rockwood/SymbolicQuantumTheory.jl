# Maps

A **map** $f:X\to Y$ is an arrow with a specified domain $X$ and codomain
$Y$. We can reason about $f$ without a formula for its action on points.
Declaring only these endpoints gives $f$ the default space
$\mathrm{Maps}(X,Y)$. A more specific [function space](function_spaces.md)
can supply guarantees about how $f$ acts.

## Naming a map

A primitive map's [structural identity](../interface.md) includes its
name, distinguished function space, signature and declared properties.

| Declarations | Interpretation |
| --- | --- |
| $f:X\to Y$ declared twice with the same space, signature and properties | Both declarations refer to the same map. |
| $T$ declared in $\mathrm{Maps}(V,W)$ and separately in $\mathrm{Hom}_{\mathbb F}(V,W)$ | Distinct symbols with matching endpoints. |
| $f,g:X\to Y$ | Two parallel symbols. Their equality is an open question. |
| $f:X\to Y$ and $f:X\to Z$, with $Y\ne Z$ | The name is reused for maps with different codomains. |
| $A$ declared unitary and separately declared Hermitian in the same endomorphism space | Distinct symbols. Neither declaration supplies the other property. |

The linear map in the second row belongs to both
$\mathrm{Hom}_{\mathbb F}(V,W)$ and $\mathrm{Maps}(V,W)$. Its distinguished
space remains $\mathrm{Hom}_{\mathbb F}(V,W)$. The other declaration
leaves linearity unknown.

Only parallel maps have an equality to consider. Different names alone
do not establish mathematical inequality. A relation may identify the
two arrows.

**Parallel maps.** The diagram shows that we can ask whether $f=g$.
It leaves the answer open.

$$
X\quad
\begin{array}{c}
\xrightarrow{\quad f\quad} \\
\xrightarrow{\quad g\quad}
\end{array}
\quad Y
$$

## Symbolic representation

Both primitive and composite maps are called `Map`. Each stores its
distinguished function space in `.space`. The accessors `.domain` and
`.codomain` derive the endpoints from that space. The fields `.method`
and `.arguments` describe its construction. The immutable `.properties` collection records
[declared map properties](../interface.md). These declarations
are separate from the map's type and its construction operands.

| Map | Domain | Codomain | `.method` | `.arguments` |
| --- | --- | --- | --- | --- |
| $f:X\to Y$ | $X$ | $Y$ | `identity` | `(:f,)` |
| $\mathrm{id}_X$ | $X$ | $X$ | `identitymap` | `(X,)` |
| $g\circ f$ for $g:Y\to Z$ | $X$ | $Z$ | `∘` | `(g, f)` |

The marker `identity` says that the map is atomic. It makes no claim
about how the map acts. The operation `identitymap` constructs the
mathematical identity on a particular space.

## Argument signature

A map's `.signature` groups its inputs into ordered slots. The
Cartesian product of the slot spaces must equal `.domain`
after flattening. The signature belongs to the map. Neither the grouping
of a call nor the map's construction operands in `.arguments` define it.

For example, let $V=X\times Y$ and let $b$ be an
[inner product](../algebra/inner_products.md) on $V$.

| Field | Value | Use |
| --- | --- | --- |
| `.domain` | $X\times Y\times X\times Y$ | Check composition and input membership |
| Signature spaces | $(V,V)$ | Identify the two vectors |
| `.arguments` for a primitive pairing | `(:b,)` | Record the symbol |

### Scalar rules in the signature

The signature records which slots are linear and which are
conjugate-linear over a specified field, with indices starting at one.
For a complex inner product the signature contains the following fields.

| Signature data | Value |
| --- | --- |
| `.spaces` | $(V,V)$ |
| `.field` | $\mathbb C$ |
| `.conjugate_linear` | $\{1\}$ |
| `.linear` | $\{2\}$ |

Each marked slot is additive with the other inputs fixed. A factor
$a$ comes out as $a$ from a linear slot and as $\overline a$ from a
conjugate-linear slot. A slot in neither set has no declared scalar rule. For a
form known to be linear or conjugate-linear in every slot, the linear
indices are the complement of the conjugate-linear indices.

**Decision.** A declaration giving only $f:D\to E$ has one unmarked
slot $D$, even when $D$ is a product. Both scalar index sets are empty.
For $D=X\times Y$, `f.signature.spaces` is `(X × Y,)`. The calls
`f(x, y)` and `f((x, y))` give the same [evaluation](../constructions/products.md#evaluation-and-input-boundaries).
Neither call introduces a second slot. A construction such as an inner
product supplies its own signature.

**Identity check.** Compare the ordered slot spaces, scalar field and
both index sets. For example, two maps named $b$ on $V\times V$ with
opposite choices of conjugate-linear slot are structurally distinct.
Scaling the first input by $i$ extracts $-i$ from one and $i$ from
the other. Regrouping the inputs of a call changes neither signature.

## An endomorphism need not be the identity

An **endomorphism** is any map $u:X\to X$. The identity map
$\mathrm{id}_X$ is the particular endomorphism that acts neutrally under
composition. Its meaning comes from that law, independently of any name
given to $u$.

## Left and right inverses

Given $f:X\to Y$ and $g:Y\to X$, their endpoints tell us that both
composites are endomorphisms.

$$
g\circ f:X\to X,\qquad f\circ g:Y\to Y.
$$

Each inverse law is a separate condition.

| Condition | Meaning |
| --- | --- |
| $g\circ f=\mathrm{id}_X$ | $g$ is a **left inverse** of $f$. |
| $f\circ g=\mathrm{id}_Y$ | $g$ is a **right inverse** of $f$. |

Neither condition alone implies the other in general. If both hold,
$f$ is an **isomorphism** and $g$ is its inverse, written $f^{-1}$.

**Left-inverse triangle.** Assuming $g\circ f=\mathrm{id}_X$, both
paths from the first occurrence of $X$ to the second agree.

$$
\begin{array}{ccc}
& Y & \\
f\nearrow & & \searrow g \\
X & \xrightarrow{\quad\mathrm{id}_X\quad} & X
\end{array}
$$

## What can we learn by evaluating a map?

For a point $x\in X$ and parallel maps $f,g:X\to Y$, equality of the
maps implies equality of their values.

$$
f=g\quad\Longrightarrow\quad f(x)=g(x).
$$

For functions between sets, agreement on every element also implies
equality. The core makes no general assumption that testing global
elements suffices. For example, two linear maps can agree on the zero
vector and differ on other vectors.

There is a general test using composition alone. If
$f\circ p=g\circ p$ for every $p:P\to X$ and every $P$, choose $P=X$
and $p=\mathrm{id}_X$ to recover $f=g$.

See [composition](composition.md) for the laws governing composite maps.

[Back to the overview](../../00_overview.md)
