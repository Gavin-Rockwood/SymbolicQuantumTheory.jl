# Composition

Given maps $f:X\to Y$ and $g:Y\to Z$, composition produces a new
[map](maps.md)

$$
h = g\circ f:X\to Z.
$$

The result has domain $X$, codomain $Z$, `.method = ∘`, and
`.arguments = (g, f)`. The arguments follow written order. Applying
the composite to a point starts with the rightmost argument, $f$.
The name $h$ is shorthand for the composite. It introduces no new
primitive map.

The default space of the composite is $\mathrm{Maps}(X,Z)$. A specialized
constructor for two compatible [linear map spaces](../algebra/hom.md)
returns a map in $\mathrm{Hom}_{\mathbb F}(X,Z)$ over their common field.
Separately, composition carries over [listed shared properties](composition_properties.md)
such as continuity. These properties do not change the chosen space.

**Composition and evaluation.** Follow the arrows from left to right.
The map applied first appears on the right in $g\circ f$.

$$
\begin{array}{ccccc}
X & \xrightarrow{f} & Y & \xrightarrow{g} & Z \\
x & \mapsto & f(x) & \mapsto & g(f(x))
\end{array}
$$

## When composition is defined

The codomain of $f$ must equal the domain of $g$. This check applies
to the spaces themselves, regardless of how the [signature](maps.md)
of $g$ groups its inputs. The endpoint check applies
even when one map is an identity. For example, if $X\ne Y$, then
$\mathrm{id}_X\circ f$ is undefined, whereas
$\mathrm{id}_Y\circ f$ is defined.

## Composing with an identity

After checking endpoints, apply the identity law before choosing a
generic result space or filtering shared properties. Both composites
retain the original map's signature, distinguished space and full set of declarations.

| Expression | `.arguments` | `.space` | `.properties` |
| --- | --- | --- | --- |
| $\mathrm{id}_Y\circ f$ | `(identitymap(Y), f)` | `f.space` | `f.properties` |
| $f\circ\mathrm{id}_X$ | `(f, identitymap(X))` | `f.space` | `f.properties` |

For example, let $A$ be a Hermitian operator on $H$. Both
$\mathrm{id}_H\circ A$ and $A\circ\mathrm{id}_H$ are Hermitian
because each equals $A$. This holds even though an arbitrary product
of Hermitian operators need not be Hermitian.

Composition still constructs a new map with `.method = ∘`. Simplifying
either row returns $f$. By contrast, [identity evaluation](function_spaces.md)
returns its argument immediately.

Use the same rule for a nested chain of explicit identities. For example,
$(\mathrm{id}_Y\circ\mathrm{id}_Y)\circ f$ retains the same guarantees
as $\mathrm{id}_Y\circ(\mathrm{id}_Y\circ f)$. A chain consisting
entirely of identities on $Y$ takes its space and declarations from
`identitymap(Y)`. An arbitrary endomorphism with matching endpoints
does not qualify.

## How equality affects composition

Suppose two descriptions of a system independently introduce maps

$$
f:X\to Q,\qquad g:Q\to Y.
$$

Both use the name $Q$, so the composite $g\circ f:X\to Y$ is defined.
Now give the intermediate spaces different names.

$$
f_1:X\to Q_1,\qquad g_2:Q_2\to Y.
$$

The expression $g_2\circ f_1$ has mismatched endpoints. Given a map
$u:Q_1\to Q_2$, we can instead form

$$
g_2\circ u\circ f_1:X\to Y.
$$

The choice of $u$ matters. Even when $Q_1$ and $Q_2$ are isomorphic,
different isomorphisms can give different composites.

The [structured space equality rule](../structures.md) applies this check
even when two spaces share the same vectors but use different inner
products. Keeping coordinates and preserving inner products can require
different intermediate maps.

## Grouping and equality

Because $h$ is itself a map, we can compose it with $k:Z\to W$.
There are two ways to construct the resulting map from $X$ to $W$.

| Expression | Outermost `.arguments` |
| --- | --- |
| $k\circ(g\circ f)$ | `(k, g ∘ f)` |
| $(k\circ g)\circ f$ | `(k ∘ g, f)` |

Associativity makes these maps equal. The identity laws also give

$$
\mathrm{id}_Y\circ f = f = f\circ\mathrm{id}_X.
$$

**Proposed comparison rule.** Preserve the original operands when
constructing a composite. To compare maps using just these laws, read
through nested compositions in written order and omit identity maps.
Compare the endpoints and the remaining ordered factors. In the example,
both groupings give `(k, g, f)`. If no factors remain, the endpoints
identify the space on which the identity acts.

The same factor sequence determines [property propagation](composition_properties.md#propagation-through-a-chain)
in a fixed order, independent of the written grouping.
This comparison leaves the original maps intact. Further equalities,
such as a declared inverse law, belong to [relations](../relations.md).

## Evaluation at a point

Parentheses denote evaluation. The symbol $\circ$ denotes composition.
For ordinary value spaces and a [point](../spaces.md) $x\in X$, these operations satisfy

$$
h(x)=(g\circ f)(x)=g(f(x))\in Z.
$$

| Expression | Result | Outermost operation | Operands |
| --- | --- | --- | --- |
| $g\circ f$ | Map from $X$ to $Z$ | Composition | $g,f$ |
| $f(x)$ | Point of $Y$ | Evaluation | $f,x$ |
| $(g\circ f)(x)$ | Point of $Z$ | Evaluation | $g\circ f,x$ |
| $g(f(x))$ | Point of $Z$ | Evaluation | $g,f(x)$ |

The last two expressions describe the same point through different
constructions. Evaluating the identity gives $\mathrm{id}_X(x)=x$.

The expression $g(f)$ is meaningful only when $f$ itself is a point of
the domain of $g$. Matching the codomain of $f$ to the domain of $g$
authorizes only $g\circ f$. There is no fallback from evaluation to
composition.

For a function-valued result, see the [evaluation rule](function_spaces.md).

[Back to the overview](../../00_overview.md)
