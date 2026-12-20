# Conditional operations and restrictions

Distinguish a condition needed to form an expression
from a condition needed to justify a rewrite. An unknown denominator can
make a quotient undefined. Unknown commutativity leaves a product valid
in its original order.

## Restricting a map

Given a subset $D$ of $X$ with inclusion $i:D\to X$, a map $f:X\to Y$
restricts to $D$ by composition.

$$
\begin{CD}
D @>{i}>> X \\
@V{f|_D}VV @VV{f}V \\
Y @>>{\mathrm{id}_Y}> Y
\end{CD}
$$

$$
f|_D=f\circ i.
$$

The restriction has domain $D$ and codomain $Y$. Its construction uses
the existing [composition rule](maps/composition.md) and preserves $f$.
Conversely, a map defined only on $D$ supplies no values outside $D$.

## Recovering conditions from an expression

Recover domain requirements on demand from the existing expression tree.
No separate `.conditions` field or `Conditional` wrapper is needed.

1. Recursively collect the requirements of each operand in `.arguments`.
2. Use `.method` and the operands to determine the current operation's
   domain requirements. For an evaluation $f(x)$, check $x\in\operatorname{dom}(f)$.
3. Combine these requirements, removing duplicates. Check them against
   the available facts and report any unresolved conditions.

An atom has no operand requirements. Stop at its stored value.
The intended result space alone cannot certify that the operation was valid.

~~~mermaid
flowchart TD
    A["a"] --> I["Reciprocal requires a ≠ 0"]
    A --> M["Multiply"]
    I --> M
    M --> R["Product still requires a ≠ 0"]
~~~

## Checking a condition

Use the object's space, its declarations, defining laws, and the
[Relations](relations.md) supplied to the calculation. An absent
declaration leaves the question open.

| Evidence | Required to form the expression | Required only for a rewrite |
| --- | --- | --- |
| Established | Construct the result | Permit the rewrite |
| Contradicted | Reject the operation and identify the failed condition | Skip the rewrite |
| Unresolved | Retain the symbolic operation with its condition visible | Leave the expression unchanged |

These are outcomes of a local check. An unresolved condition is a
requirement on the result. It never becomes an assumption merely because
the user wrote the expression.

### Example — reciprocal

The reciprocal has domain $\mathbb{F}^{\times}$, the nonzero elements
of the [field](algebra/structures.md). For $a\in\mathbb{F}$, the check
is $a\ne 0$.

$$
\begin{array}{ccc}
\mathbb{F}^{\times} & \xrightarrow{\;\mathrm{inv}\;} & \mathbb{F}^{\times} \\
a & \mapsto & a^{-1}
\end{array}
$$

- For $a=0$, reject the reciprocal.
- For symbolic $a$ with no further information, retain $a^{-1}$ with
  the condition $a\ne 0$. The same condition applies to $a\,a^{-1}$.
- With $a\ne 0$ supplied locally, the inverse law permits the reduction
  $a\,a^{-1}=1$ in that calculation.

The expression $1$ alone cannot recover $a\ne 0$. Check the condition
before delegating cancellation to [scalar arithmetic](symbolic_integration.md).
Keep the original
expression when a rewrite would erase an unresolved requirement.
If a local assumption permits the rewrite, the equality holds under
that assumption. To check it again under different relations, start
from the original expression.

### Example — a compatible pair

For $f:X\to Z$, $g:Y\to Z$, $a:W\to X$, and $b:W\to Y$, the ordinary
pair $\langle a,b\rangle$ already maps into $X\times Y$. Treating it as
a map into the [pullback](constructions/pullbacks.md) requires

$$
f\circ a=g\circ b.
$$

If this is unresolved, the ordinary pair remains usable. To recover
the pending equation for a pullback pairing, read $f,g$ from the target
pullback and $a,b$ from the pairing. Applying a projection law too early
would discard the information needed to reconstruct the equation.

### Example — an optional rewrite

For endomorphisms $A,B:X\to X$, the product $A\circ B$ is defined.
If a reordering rule needs $A\circ B=B\circ A$ and this equality is
unknown, keep $A\circ B$. The expression itself acquires no condition.

## Endpoint mismatches

An endpoint mismatch remains an error. For $u:W\to X$, composing
$f|_D$ directly with $u$ fails the endpoint check. To use the restriction,
supply a map $v:W\to D$ with $i\circ v=u$. The composite is then
$f|_D\circ v$.

[Back to the overview](../00_overview.md)
