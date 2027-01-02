# Products

Suppose $f:P\to X$ and $g:P\to Y$ describe two quantities that depend on
the same parameter. Can we combine them into one map and recover each
quantity independently? A **product** provides exactly this operation.

## Strict associativity

A symbolic Cartesian product has one ordered list of factors. Parentheses
do not affect its identity.

$$
(X\times Y)\times Z = X\times Y\times Z = X\times(Y\times Z).
$$

All three expressions have the same operands, in order $X,Y,Z$.
This is a choice of representation. The universal property alone
determines a product only up to a unique isomorphism respecting its
projections.

## The product and its projections

When a product of $X$ and $Y$ exists, choose a space $X\times Y$ and
two maps called projections.

$$
X \xleftarrow{\;\pi_1\;} X\times Y \xrightarrow{\;\pi_2\;} Y
$$

Here $X$ and $Y$ each occupy one factor position. The projections
distinguish the two positions even when $X=Y$.
Their endpoints alone do not establish that the space is a product.
The following requirement does.

## The universal property

For every space $P$ and pair of maps $f:P\to X$ and $g:P\to Y$,
there is a **unique** map $\langle f,g\rangle:P\to X\times Y$
that makes both triangles commute.

$$
\begin{array}{ccccc}
& & P & & \\
& f\,\swarrow & \Big\downarrow{\scriptstyle\,\langle f,g\rangle} & \searrow\,g & \\
X & \xleftarrow{\;\pi_1\;} & X\times Y & \xrightarrow{\;\pi_2\;} & Y
\end{array}
$$

Following the middle arrow and then either projection recovers the
corresponding map.

$$
\pi_1\circ\langle f,g\rangle=f,\qquad
\pi_2\circ\langle f,g\rangle=g.
$$

Uniqueness gives a way to prove equality. Two maps into a product are
equal if their first projections agree and their second projections
agree. In particular, for any $h:P\to X\times Y$,

$$
\langle\pi_1\circ h,\pi_2\circ h\rangle=h.
$$

Taking $h$ to be the identity gives
$\langle\pi_1,\pi_2\rangle=\mathrm{id}_{X\times Y}$.

## Pairing maps and taking their product

Pairing uses one input twice. The **product of maps** takes two inputs
independently. Given $u:X\to U$ and $v:Y\to V$, define

$$
u\times v=\langle u\circ\pi_1,v\circ\pi_2\rangle:
X\times Y\to U\times V.
$$

For ordinary Cartesian products, the difference is visible on points.

$$
\begin{array}{ccc}
P & \xrightarrow{\;\langle f,g\rangle\;} & X\times Y \\
p & \mapsto & (f(p),g(p)) \\
X\times Y & \xrightarrow{\;u\times v\;} & U\times V \\
(x,y) & \mapsto & (u(x),v(y))
\end{array}
$$

Each input and output in the point rows is a single point of its
respective space. For example, $(x,y)$ is a point of $X\times Y$.

## Indexed projections

Indices count individual factors from the left, starting at one. A
nonempty list of in-range indices selects factors in the requested
order. Consecutive indices select a block. Reordering or repeating
indices gives a map built from the same projections. For a point
$p=(x,y,z)$, either
grouping of the product gives the same projections.

$$
X\times Y \xleftarrow{\;\pi_{1,2}\;} X\times Y\times Z
\xrightarrow{\;\pi_{2,3}\;} Y\times Z
$$

| Projection | Value at $p$ |
| --- | --- |
| $\pi_1$ | $x$ |
| $\pi_2$ | $y$ |
| $\pi_3$ | $z$ |
| $\pi_{1,2}$ | $(x,y)$ |
| $\pi_{2,3}$ | $(y,z)$ |
| $\pi_{2,1}$ | $(y,x)$ |
| $\pi_{1,1}$ | $(x,x)$ |

The binary product laws still apply when an input spans several factors.
Use the projections onto the corresponding blocks. For example, if
$f:P\to X\times Y$ and $g:P\to Z$, then

$$
\pi_{1,2}\circ\langle f,g\rangle=f,\qquad
\pi_3\circ\langle f,g\rangle=g.
$$

For the other split, the two projections are $\pi_1$ and $\pi_{2,3}$.
The product space stays the same.

## Evaluation and input boundaries

For $h:X\times Y\times Z\to W$ and $x\in X$, $y\in Y$, $z\in Z$,
all four calls evaluate $h$ on the same ordered point $p=(x,y,z)$.

| Call | Grouping supplied by the caller |
| --- | --- |
| `h(x, y, z)` | Three individual factors |
| `h((x, y), z)` | First two factors together |
| `h(x, (y, z))` | Last two factors together |
| `h((x, y, z))` | One product point |

Each evaluation has the same operands `(h, p)`. Only Cartesian product
grouping disappears. Factor order and membership still matter, and a
map supplied as one factor retains its own construction and arguments.

The [map's signature](../maps/maps.md#argument-signature) fixes the input
blocks used by its laws across all four calls. With only the endpoints
declared, $h$ has one unmarked slot $X\times Y\times Z$.
If the signature is explicitly
$(X\times Y,Z)$, the second argument in a linearity rule always means
$z$, even when the caller writes `h(x, (y, z))`.

### How a product map selects its inputs

Let $f:X\times Y\to A$ and $g:Z\to B$. The product map $f\times g$
retains `.method = ×` and `.arguments = (f, g)`. Its domain has three
ordered factors. The domain of $f$ consumes the first two and the domain
of $g$ consumes the third, regardless of how the caller grouped them.

$$
\begin{array}{ccccc}
X\times Y\times Z & \xrightarrow{\;\pi_{1,2}\;} & X\times Y & \xrightarrow{f} & A \\
(x,y,z) & \mapsto & (x,y) & \mapsto & f(x,y) \\
X\times Y\times Z & \xrightarrow{\;\pi_3\;} & Z & \xrightarrow{g} & B \\
(x,y,z) & \mapsto & z & \mapsto & g(z)
\end{array}
$$

Pairing the two paths gives

$$
f\times g=\langle f\circ\pi_{1,2},g\circ\pi_3\rangle.
$$

For example, even the call `(f × g)(x, (y, z))` yields $(f(x,y),g(z))$.
The constituent domains already specify the split. An arbitrary map
$h$ on the same domain need not admit such a decomposition.

## Example — a trajectory with its time coordinate

Let $T$ and $Q$ be single factors representing time and configuration,
and let $q:T\to Q$ be a trajectory. Pairing $q$ with the identity
retains the time coordinate.

$$
s=\langle\mathrm{id}_T,q\rangle:T\to T\times Q.
$$

The product laws immediately give $\pi_1\circ s=\mathrm{id}_T$ and
$\pi_2\circ s=q$. Thus $s$ is a right inverse of the time projection.
Conversely, any right inverse $r$ of $\pi_1$ has this form, since

$$
r=\langle\pi_1\circ r,\pi_2\circ r\rangle
=\langle\mathrm{id}_T,\pi_2\circ r\rangle.
$$

This recovers the trajectory example in the [quantum overview](../../quantum/formalisms.md)
using products and composition alone.

## Factor order

The swap map $\langle\pi_2,\pi_1\rangle:X\times Y\to Y\times X$
exchanges the factors. Even when both factors are $X$, the swap can act
nontrivially on $X\times X$.

## Working with products in Julia

The [Cartesian product notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/cartesian_products.ipynb)
uses `X × Y × Z` for the space and `productpoint(x, y, z)` for a point.
Use `projection(X × Y × Z, 1, 2)` for the first two factors.
For maps sharing an input, `pairing(f, g)` applies both maps to that
input. For independent inputs, `f × g` splits the product point
according to the domains of $f$ and $g$.

[Back to the overview](../../00_overview.md)
