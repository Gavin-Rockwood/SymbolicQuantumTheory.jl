# Relations and rewriting

A relation in this first specification is an equation between parallel
maps or between points of the same space. Writing an equation, assuming
it, and proving it are three separate acts.

## What counts as equal?

| Question | Example | Justification |
| --- | --- | --- |
| Are these the same expression? | Two occurrences of $g\circ f$ with the same operands | Same construction |
| Do they agree by the core laws? | $(g\circ f)(x)=g(f(x))$ | Evaluation of a composite |
| Do they agree under additional assumptions? | $g(f(x))=x$ | Sufficient if $g$ is a left inverse of $f$ |

The [composition laws](maps/composition.md) hold throughout the core.
Additional assumptions apply within the derivation that uses them.
An equality that remains unproved carries no claim of inequality.

## Substitution

Equal expressions can replace one another wherever the result remains
well defined. For parallel maps $u,v:X\to Y$, suppose $u=v$. Given
$a:W\to X$, $b:Y\to Z$, and $x\in X$, we can deduce

$$
b\circ u\circ a=b\circ v\circ a,
\qquad u(x)=v(x).
$$

Likewise, if $x=y$ in $X$, then $u(x)=u(y)$. These rules allow us to
use an equation inside a larger expression. The replacement must belong
to the required space and preserve map endpoints. It may retain a more
specific distinguished space. Preserve [domain conditions](domains.md)
and all established mathematical properties of the replaced expression
within the scope of the equality.

### Naming a product

Let $A,B$ be unitary operators on the same Hilbert space and define

$$
C := A\circ B.
$$

[Composition](maps/composition_properties.md) establishes unitarity.
Naming the result preserves it, so a query about $C$ can use unitarity
directly. In particular,

$$
C^\dagger C = B^\dagger A^\dagger A B = I.
$$

Here $C$ names the whole expression. It retains the product's space,
properties and domain requirements. No second property list is needed
for naming. The composition list governs what follows from the factors.
Naming preserves everything already established about the product.

If $C$ was declared independently and $A\circ B=C$ is only a local
assumption, unitarity holds for $C$ within that derivation. Keep this
fact local. Adding it to the declaration would change the
[structural identity](interface.md) of $C$.

## Worked example — a left inverse

Take $f:X\to Y$ and $g:Y\to X$. Assume only

$$
g\circ f=\mathrm{id}_X.
$$

For any $a:W\to X$, associativity exposes the pair to which the
assumption applies. The identity law then completes the derivation.

$$
g\circ(f\circ a)=(g\circ f)\circ a=\mathrm{id}_X\circ a=a.
$$

For a point $x\in X$, the same assumption gives a point equality by
evaluation.

$$
g(f(x))=(g\circ f)(x)=\mathrm{id}_X(x)=x.
$$

We cannot conclude that $f\circ g=\mathrm{id}_Y$. We can still prove
something about the reverse composite. Writing $p=f\circ g:Y\to Y$,
we obtain

$$
p\circ p=f\circ(g\circ f)\circ g=f\circ g=p.
$$

Thus $p$ is **idempotent**. Applying it twice has the same effect as
applying it once.

**A derived commutative square.** The same assumption implies that $p$
fixes every point in the image of $f$. The two paths from the upper
left to the lower right agree.

$$
\begin{CD}
X @>{f}>> Y \\
@V{\mathrm{id}_X}VV @VV{p}V \\
X @>>{f}> Y
\end{CD}
$$

$$
p\circ f=f\circ(g\circ f)=f\circ\mathrm{id}_X=f.
$$

## From equations to rewrites

The [symbolic integration plan](symbolic_integration.md) describes how
the core checks a match before accepting a rewrite.
Equality is symmetric. A rewrite chooses a direction for a particular
purpose. To simplify the example, use

$$
g\circ f\;\longrightarrow\;\mathrm{id}_X.
$$

This rule applies to the declared pair $g,f$ wherever they occur
consecutively in a composite, regardless of grouping. It preserves
their order. Expanding the identity back into the pair is also valid,
but applying both directions automatically could loop.

## The Relations object

Keep the expression as written until a calculation requests a transformation.
One immutable `Relations` object collects assumptions, equations, and
directed rules. An algebra can carry its defining relations, and a
calculation can supply additional relations locally. Omitting the local
collection leaves the defining laws, relations, and declarations intact.

| Field | Contents | Example |
| --- | --- | --- |
| `.assumptions` | Additional properties and conditions | $T$ is additive |
| `.equations` | Symmetric equalities | $A\circ B=B\circ A$ |
| `.rules` | Directed transformations | $A\circ B\longrightarrow B\circ A$ |

An assumption can supply a condition required by an existing rule.
For example, an expansion rule can use additivity to replace $T(v+w)$
by $T(v)+T(w)$. Assuming additivity for one expansion leaves the
[declaration query](interface.md) for $T$ unchanged.

### Returning local facts from substitution

An equality substitution returns the rewritten expression together with
the relations available for the next step. Start with the supplied
collection $R$. For each established mathematical property of the
replaced term, retain its parameters and record the fact about the
replacement in the extended collection's assumptions. Use the existing
collection unchanged if there are no new facts.

For example, let $A,B,C$ be operators on the same Hilbert space.
Declare only $A$ and $B$ unitary.
Supply the local equation $R=\{AB=C\}$ and substitute $AB\to C$ inside
$C^\dagger AB$. The two steps are

$$
\begin{aligned}
(C^\dagger AB, R) &\longrightarrow (C^\dagger C, R'), \\
(C^\dagger C, R') &\longrightarrow (I, R'), \\
R' &= R\cup\{\operatorname{Unitary}(C)\}.
\end{aligned}
$$

Here $\operatorname{Unitary}(C)$ abbreviates the two local assumptions
$\operatorname{Isometry}(C)$ and $\operatorname{Coisometry}(C)$, following
the [same expansion](interface.md#normalizing-map-declarations) as a declaration.
The first step transfers these facts from the matched product $AB$ to $C$.
The second step uses that fact. Both $C$ and $R$ remain unchanged.
With $R$ alone, a direct unitarity lookup for $C$ still finds no entry.
The transferred fact travels with the premises in $R'$.

Transfer applies only after checking that the substitution is valid
under the current relations, including its [domain conditions](domains.md).
It requires equality of the matched terms. A directed transformation
alone supplies no such guarantee. There is no search through unrelated
equations for further consequences.

### Preserving guarantees of enclosing expressions

**Decision.** After transferring facts for the matched term, rebuild
each enclosing expression from the inside out. Use [`satisfies`](interface.md#scope-of-a-query)
with the extended relations to check its previously established
guarantees. Record a local fact for the rebuilt expression only when
the query cannot recover that guarantee and equality justifies transfer.
Preserve the same parameters and domain checks at each step.

For example, let $D$ also be unitary. Substituting $AB\to C$ in
$D(AB)$ gives $DC$ with the same $R'$ as above.

| Query | Result |
| --- | --- |
| `satisfies(C, Unitary(), R′)` | Established by transfer |
| `satisfies(D ∘ C, Unitary(), R′)` | Established by composition |
| `satisfies(D ∘ C, Unitary(), R)` | Unresolved with the original equation alone |
| `hasprop(C, Isometry())` | Undeclared even after transfer |

There is no need to store unitarity of $DC$. If the original collection
also assumes $D(AB)$ is Hermitian, the composition rules cannot recover
that fact for $DC$. Equality of the enclosing products then warrants
adding $\operatorname{Hermitian}(DC)$ to the returned local assumptions.

### Extending and combining relations

Use `extend(R, ...)` to add entries to a collection and `R₁ ∪ R₂` to
combine existing collections. Both return a new `Relations` object.
For example, extending an algebra's defining relations with a local
assumption leaves the original algebra unchanged.

The union $C\cup D$ takes the set union of
each corresponding field. Duplicate entries occur once. Neither operand
changes, and neither takes precedence.

$$
\begin{aligned}
C\cup D &= D\cup C, \\
(C\cup D)\cup E &= C\cup(D\cup E), \\
C\cup C &= C, \\
C\cup\varnothing &= C.
\end{aligned}
$$

Here $\varnothing$ denotes the empty collection. Union collects the supplied
statements without proving their consistency or choosing a rewrite order.

~~~mermaid
flowchart TD
    C[Defining relations] --> U[Union]
    L[Local relations] --> U
    U --> R[Relations]
    R --> T[Transformation]
    S[Rewrite strategy] --> T
~~~

### One equation, two useful directions

Let $A,B:X\to X$ and assume $A\circ B=B\circ A$. The square
commutes under this assumption.

$$
\begin{CD}
X @>{A}>> X \\
@V{B}VV @VV{B}V \\
X @>>{A}> X
\end{CD}
$$

Starting from $A\circ B\circ A$, either direction can bring the
two copies of $A$ together.

| Selected rewrite | Result after one replacement |
| --- | --- |
| None | $A\circ B\circ A$ |
| $A\circ B\longrightarrow B\circ A$ | $B\circ A\circ A$ |
| $B\circ A\longrightarrow A\circ B$ | $A\circ A\circ B$ |

The equality authorizes either replacement. It gives no reason to prefer
one ordering. Require an explicit direction when using an equation as a
rewrite. A predefined simplification rule can already specify its direction.

If one collection supplies the first rule and another supplies the reverse,
their union retains both. Alternating them would undo every step.
The operation requesting a rewrite selects a strategy, such as a single
replacement or a fixed target ordering. Reversing the order of the union
must leave that choice unchanged.

### Scope checks

1. Check that a replacement preserves the endpoints of a map or the
   space of a point. An assumption cannot repair mismatched endpoints.
2. Apply a conditional rule only when its conditions are supplied by a
   defining law, a declaration, or the supplied relations.
3. Repeat the calculation on the original expression without the
   assumption. A rule that depended on it must now leave the expression
   unchanged unless the condition is independently established.

The transformed expression can be reused. Its equality to the original
remains conditional on the assumptions used. No global state or proof
search is required. See [conditional operations](domains.md) for the
difference between a missing rewrite condition and an unresolved domain.

[Back to the overview](../00_overview.md)
