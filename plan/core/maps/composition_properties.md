# Properties preserved by composition

For the first quantum mechanics backend, keep one small constant tuple
of property kinds in a dedicated maps file (proposed location
`src/core/maps/composition_properties.jl`). Include a property only if
composition always preserves it for compatible operands. Start with the
properties needed by the supported constructions.

## Construction rule

For $f:X\to Y$ and $g:Y\to Z$, check the endpoints first.
[Composition with an identity](composition.md) preserves the other
map's space and all its declarations, bypassing this list.
Otherwise choose the result space and, for each listed property,
check both maps using their declarations, the defining guarantees
of their function spaces and fixed checks such as boundedness of a
linear map with finite-dimensional domain. Require matching parameters, such as the
scalar field for linearity, and compatible structures on $Y$.

Record the shared property in the composite's immutable `.properties`
unless the result space already guarantees it. A missing guarantee leaves the property
unknown. Constructors never consult local [relations](../relations.md).

Linearity below concerns the whole map. Matching slot numbers alone
cannot transfer argument-specific laws through composition. The outer
map's [signature](maps.md) groups inputs from the intermediate space,
whereas the composite takes its inputs from the domain of the inner map.

| Property | Carry over? | Condition |
| --- | --- | --- |
| Continuous | Yes | The topology on the intermediate space agrees. |
| Linear | Yes | Both maps are linear over the same field. |
| [Bounded linear](../algebra/bounded_maps.md) | Yes | The field and intermediate norm agree. Multiply known bounds to obtain a bound for the composite. |
| Injective | Yes | Both maps are injective. |
| Isometry | Yes | Both maps are isometries for compatible inner products. |
| Coisometry | Yes | Both maps are coisometries for compatible inner products. |
| Hermitian | No | Two Hermitian operators can fail to commute. |
| Idempotent | No | A product of projections need not be a projection. |

The [unitary shorthand](../interface.md#normalizing-map-declarations)
expands before propagation. For bounded linear maps $A:H\to K$ and
$B:K\to L$ with matching inner product on $K$, the two checks are
independent.

$$
\begin{aligned}
(BA)^\dagger BA &= A^\dagger(B^\dagger B)A = I_H
    &&\text{if both are isometries},\\
BA(BA)^\dagger &= B(AA^\dagger)B^\dagger = I_L
    &&\text{if both are coisometries}.
\end{aligned}
$$

When both checks succeed, `satisfies(B ∘ A, Unitary())` succeeds.
A single shared component licenses only its own cancellation.

## Propagation through a chain

**Decision.** Reassociation must give the same construction guarantees.
Keep the written tree in `.arguments`. After checking endpoints, use the
[ordered factors](composition.md#grouping-and-equality) for propagation.
Flatten nested compositions and omit explicit identities. With zero or
one factor left, apply the identity rules above.

For two or more factors, start at the left of the written list and
combine the accumulated map with the next factor on its right. Check
the resulting map's own guarantees at each step. Ignore intermediate
groupings in the input tree. Evaluation still starts at the right.

For example, take linear maps with $H$ infinite-dimensional.

$$
H \xrightarrow{f} \mathbb C \xrightarrow{g} H \xrightarrow{h} H
$$

Suppose $f$ is bounded and boundedness of $h$ is unknown. Both
$(h\circ g)\circ f$ and $h\circ(g\circ f)$ give `(h, g, f)`.

1. $h\circ g$ is bounded by the [finite-domain rule](../algebra/bounded_maps.md)
   because it is linear on $\mathbb C$.
2. Composing that bounded map with $f$ gives a bounded composite.

Both trees must pass the boundedness check. Neither establishes a bound
for $h$. The fixed order can miss facts available from other groupings.
The constructor does not search for them.

A [context-aware query](../interface.md#scope-of-a-query) uses the same
factor order and rules. It may use local facts about the entire map,
individual factors and accumulated products. These facts stay in the
query's scope and never enter the constructed map's `.properties`.

## Examples

Two continuous maps in ordinary map spaces give a continuous composite
in $\mathrm{Maps}(X,Z)$. If both maps instead belong to compatible
linear map spaces, their composite belongs to $\mathrm{Hom}_{\mathbb F}(X,Z)$
and still carries continuity when both inputs guarantee it.

For the Pauli operators $X$ and $Z$, both inputs are unitary and Hermitian.
Their product is unitary, but

$$
(ZX)^\dagger=XZ=-ZX.
$$

Both unitary components survive. Hermiticity does not. Even for a commuting pair,
deriving Hermiticity from commutation requires an additional premise.
Leave such deductions to explicit rewrites or a future proof engine.

[Back to composition](composition.md)
