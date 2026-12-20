# Linear map spaces

For [vector spaces](vector_spaces.md) over a common field, write $\mathrm{Hom}_{\mathbb{F}}(V,W)$ for the linear maps from $V$ to $W$.
Addition and scalar multiplication are defined pointwise.

$$
(S+T)(v)=S(v)+T(v),\qquad (\lambda T)(v)=\lambda T(v).
$$

These operations make the collection itself a vector space. A linear
map can therefore also serve as a point of this space. The zero map
sends every input to $0_W$.

If $T:V\to W$ and $U:W\to Z$ are linear over $\mathbb{F}$, then
$U\circ T:V\to Z$ is linear over the same field. For maps from $V$ to
itself, both addition and composition are available. The identity map
is the unit for composition, and the order of factors still matters.

## Algebra structure and defining relations

The elements of $\mathrm{End}_{\mathbb{F}}(V)$ are linear maps $V\to V$.
The space carries an `AlgebraStructure` with vector addition, scalar
multiplication, and an associative bilinear product given by composition.
The identity map is its unit.

A particular algebra can also carry a [Relations](../relations.md)
collection. For example, in a unital algebra with generators $a$ and
$a^{\dagger}$, the bosonic equation and one possible ordering rule are

$$
aa^{\dagger}-a^{\dagger}a=I,\qquad
aa^{\dagger}\longrightarrow a^{\dagger}a+I.
$$

The equation constrains the generators. The rule chooses an order for
their products. Changing the ordering convention preserves the equation.
This equation is specific to the example and does not hold for arbitrary
endomorphisms.

## One space, two structures

`Maps(X, Y)` produces a `Space{MapSpace}`. For vector spaces over a
common field, `Hom(V, W)` combines a `HomSpace` with a specialization
of `VectorSpaceStructure`. Both `MapSpace` and `HomSpace` specialize
`AbstractFunctionSpace`. Use `Hom(F, V, W)` to specify the field when
the choice is ambiguous. The space `End(F, V)` is `Hom(F, V, V)`.
Its `AlgebraStructure` supplies composition as multiplication.

~~~mermaid
flowchart TD
    H["Hom(V, W)"] --> F[HomSpace]
    H --> V[VectorSpaceStructure]
    F --> E[Evaluate maps]
    F --> L[Preserve linear combinations of inputs]
    V --> A[Form linear combinations of maps]
    E --> P[Evaluate a sum pointwise]
    A --> P
~~~

For $S,T\in\mathrm{Hom}_{\mathbb{F}}(V,W)$, the two components
support different operations.

| Expression | Rule used |
| --- | --- |
| $T(v+w)=T(v)+T(w)$ | Each member of the Hom space is linear. |
| $S+T=T+S$ | The Hom space itself has vector addition. |
| $(S+T)(v)=S(v)+T(v)$ | The vector addition on this function space is defined pointwise. |

The last rule connects both structures. It follows from the pointwise definition above.
An arbitrary vector space structure on a collection of functions would
need its own compatibility rule.

Use [structure queries](../structures.md) to select the component
for dispatch. The inclusion
$\mathrm{Hom}_{\mathbb{F}}(V,W)\subseteq\mathrm{Maps}(V,W)$
also depends on the specific endpoints, which are stored as values.

## Evaluation on a linear map space

Additional properties of evaluation require their own justification.
For example, evaluating a linear map at a vector is linear in either
input when the other is fixed. Scaling both inputs by $\lambda$ gives
$(\lambda L)(\lambda v)=\lambda^2 L(v)$, so evaluation generally
fails to be linear on the Cartesian product.

## Example — a time-dependent operator

Consider a time-dependent linear operator $A$ on a vector space $V$.
Evaluating $A$ at a time should leave us with an operator we can apply
to a vector. The [function space](../maps/function_spaces.md) of $A$ tells us what each evaluation returns.

For example, take time $T=\mathbb{R}$ and a finite-dimensional complex
vector space $V$. Suppose we declare a smooth family of linear operators

$$
A\in C^\infty(T,\mathrm{Hom}_{\mathbb{C}}(V,V)).
$$

Here smoothness refers to the real time parameter.

$$
\begin{array}{ccc}
T & \xrightarrow{\;A\;} & \mathrm{Hom}_{\mathbb{C}}(V,V) \\
t & \mapsto & A(t) \\
V & \xrightarrow{\;A(t)\;} & V \\
v & \mapsto & A(t)(v)
\end{array}
$$

| Expression | Representation | Distinguished space |
| --- | --- | --- |
| $A$ | Map | $C^\infty(T,\mathrm{Hom}_{\mathbb{C}}(V,V))$ |
| $A(t)$ | Map | $\mathrm{Hom}_{\mathbb{C}}(V,V)$ |
| $A(t)(v)$ | Point | $V$ |

Replacing the outer smooth function space by the default space of all
maps removes the smoothness guarantee. Each $A(t)$ remains complex linear
because the codomain is unchanged.

[Back to the overview](../../00_overview.md)
