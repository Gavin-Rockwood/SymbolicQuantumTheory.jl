# Structured spaces

Every space uses the same symbolic representation, `Space{S}`. The parameter
`S` identifies the kinds of structure available. The space retains its
underlying space and the data realizing those structures. For example,
the kind of an inner product tells us which laws apply, while the actual
pairing determines the value of an inner product.

## Specialization

Use an abstract subtype when a child supplies the parent's operations
and laws and adds mathematical data. A further condition on existing
data can be expressed as a property. Each arrow points to a more
specialized structure kind.

~~~mermaid
flowchart TD
    S[AbstractStructure] --> G[GroupStructure]
    G --> V[VectorSpaceStructure]
    V --> I[InnerProductStructure]
    S --> T[TopologicalStructure]
    S --> M[MetricStructure]
    S --> B[BundleStructure]
    B --> VB[VectorBundleStructure]
    S --> F[AbstractFunctionSpace]
    F --> FS[MapSpace]
    F --> H[HomSpace]
~~~

An inner product space supplies the same vector addition and scalar
multiplication as its underlying vector space, together with a pairing.
Asking for its vector structure recovers those existing operations.
There is no need to declare a second copy of the parent structure.
The group operation inherited by a vector space is addition. Its
commutativity is a defining law of the vector structure.

## Constructing operation maps on demand

**Decision.** Store the data defining each operation in the structure.
When an operation is requested, select the structure and construct a
[map](maps/maps.md) on the owning space. The space never stores a
generated map that refers back to it.

For a vector space $V$ over $\mathbb F$, the two constructors give

$$
\begin{array}{ccc}
V\times V & \xrightarrow{\;a_V\;} & V \\
(v,w) & \mapsto & v+w \\
\mathbb F\times V & \xrightarrow{\;\mu_V\;} & V \\
(\lambda,v) & \mapsto & \lambda v
\end{array}
$$

| Map | `.method` | `.arguments` for an unambiguous choice |
| --- | --- | --- |
| $a_V$ | `addition` | `(V,)` |
| $\mu_V$ | `scalar_multiplication` | `(V,)` |

For example, `addition(V)` constructs $a_V$ and `addition(V)(v,w)`
evaluates it. For $T:V\to W$, the composite $T\circ a_V$ passes the
ordinary endpoint check. If several structures supply an operation,
require an explicit choice and retain it in the map's operands.

Repeated requests with the same choice give structurally equal maps.
Equality and hashing of the space use the defining data directly,
without constructing any operations. The same principle applies to
laws involving these maps. Form their equations from the operations
when needed so the stored laws cannot refer back to the owning space.

## Composition

Use a tuple when structures can be specified independently. For example,
`Space{Tuple{InnerProductStructure, TopologicalStructure}}` carries an
inner product and a specified topology. Neither the order of the tuple
nor the order of declarations should change which structures are available.

Compatibility is a separate mathematical claim. To use the specified
topology as a vector space topology, addition and scalar multiplication
must be continuous. To identify it with the topology induced by the
inner product requires a further equality. Keep these claims explicit.

## Structural equality of structured spaces

For endpoint checks, compare the underlying space, the set of declared
structures with their defining data, and the set of declared properties.
Compare the data structurally. Reordering independent declarations has
no effect. Keep the order of mathematical operands such as the factors
of a Cartesian product. Local relations leave structural identity intact.

For example, let $V=\mathbb C^2$ and equip it with two inner products.

$$
\langle x,y\rangle_1=x^\dagger y,\qquad
\langle x,y\rangle_2=x^\dagger G y,\qquad
G=\begin{pmatrix}1&0\\0&2\end{pmatrix}.
$$

Call the resulting spaces $H_1$ and $H_2$. They share the same vector
operations and structure kind. The pairing differs. For the coordinate
swap $S$ the adjoints are

$$
S=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
S^{\dagger_1}=S,\qquad
S^{\dagger_2}=G^{-1}S^\dagger G
=\begin{pmatrix}0&2\\1/2&0\end{pmatrix}.
$$

Thus the swap is self-adjoint on $H_1$ and fails to be self-adjoint
on $H_2$. Matching the underlying vector space alone would let a
rewrite use the wrong adjoint.

For $f:X\to H_1$ and $g:H_2\to Y$, the endpoint check
requires an explicit choice of map between the two spaces.

$$
X\xrightarrow{f}H_1\xrightarrow{j}H_2\xrightarrow{g}Y.
$$

Choosing $j(v)=v$ keeps the coordinates and gives a linear map.
Choosing $j(v)=G^{-1/2}v$ preserves the inner product. The two choices
give different maps, so [composition](maps/composition.md) should
never insert either one silently.

## Structure queries

A query checks each declared kind and its ancestors. For example, take
the composite space above.

| Requested kind | Result | Reason |
| --- | --- | --- |
| Inner product | Yes | Directly declared |
| Vector space | Yes | Inherited through the inner product |
| Group | Yes | Inherited through the vector space |
| Topological space | Yes | Directly declared |

Abelian groups and Hilbert spaces are [named classifications](interface.md).
The vector space laws establish that the additive group is abelian.
Recognizing a Hilbert space also requires completeness in the metric
induced by the inner product.

`hasstructure` asks whether a kind is available. `structure` retrieves
the corresponding data. If several distinct structures match, a query
for data should require disambiguation rather than select by tuple order.

In Julia, `Space{<:VectorSpaceStructure}` covers a single qualifying
structure parameter. A tuple containing a qualifying kind needs the
structure query. The same mathematical operation should work in both cases.

For a composite space, the operation selects the structure it needs
through this query. Dispatch then uses the selected component. Rules
that require two structures can request both. Tuple order gives neither
component priority. The [linear map space](algebra/hom.md)
illustrates all three cases.

## Consequence for maps

A space inherits operations from its parent structure. A map between
two such spaces still needs its own preservation laws. For example,
doubling a vector is linear but generally changes its inner product
with itself. The [shared interface](interface.md) describes how a
map records which operations it preserves.

[Back to the overview](../00_overview.md)
