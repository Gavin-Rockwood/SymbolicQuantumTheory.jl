# Scalars and rewriting

The core owns the mathematical objects. Symbolics.jl handles scalar
algebra and SymbolicUtils.jl applies rewrite rules. The proposed
integration keeps a single representation of each map throughout a
calculation.

| Responsibility | Owner |
| --- | --- |
| Spaces, membership, endpoints, composition and domain checks | Mathematical core |
| Arithmetic on supported real and complex scalar expressions | Symbolics.jl |
| Pattern matching and application of directed rules | SymbolicUtils.jl |
| Choice of rules, their mathematical conditions and local facts | Core or the relevant quantum formalism |

## Sharing functions with Symbolics

When SQT extends a public Symbolics function, import the existing
function in the layer that defines the first SQT method. Add methods
for SQT types and re-export the same binding from
[`SymbolicQuantumTheory.jl`](../../src/SymbolicQuantumTheory.jl).
This keeps `simplify`, `substitute`, `expand`, `terms` and `factors`
available unqualified in notebooks that load both packages in either order.

For example, `expand((x + y)^2)` uses the scalar expansion rules.
`expand((A + B) * C)` distributes a quantum product while retaining
the order of its operators. Both calls use `Symbolics.expand`.
The [integration tests](../../test/core/symbolic/integration.jl) check
shared bindings and both import orders.

Distinct types can share a name. Use `SymbolicQuantumTheory.Equation`
for an equation in a set of SQT relations and `Symbolics.Equation` for
a Symbolics equation when both modules are in scope.

## Where a scalar enters the core

Suppose $A,B\in\mathrm{End}_{\mathbb C}(V)$ and $a,b\in\mathbb C$.
Write $AB=A\circ B$. Consider

$$
a(AB)+b(AB)=(a+b)(AB).
$$

The core recognizes the same ordered map expression twice and uses
distributivity in the endomorphism space. Symbolics.jl handles $a+b$.
The result still belongs to $\mathrm{End}_{\mathbb C}(V)$. Replacing
the second $AB$ with $BA$ blocks this collection unless an available
relation establishes equality.

~~~mermaid
flowchart TD
    E["a(AB) + b(AB)"] --> M["Match the ordered factors"]
    M --> S["Combine scalar coefficients"]
    M --> P["Retain the map A ∘ B"]
    S --> R["Rebuild the scaled map"]
    P --> R
~~~

**Decision.** Accept native Symbolics expressions directly as coefficients
when membership in the required field is established. The core checks
membership using the scalar's known domain and the facts in scope.
This requires no custom type parameters on `Num`. If membership is
unknown, follow the [domain checks](domains.md).

Use the existing point representation when the core needs to record a
distinguished space, declarations or an unevaluated scalar-valued map
application. For $f:X\to\mathbb C$, keep the operands of $f(x)$ available
even when a scalar calculation treats the value as a single coefficient.
An abstract field alone gives no license to use real or complex identities.

The [exact coefficient guide](exact_scalars.md) describes how core and
canonical mechanics share scalar simplification and when a caller
can explicitly request a numerical approximation.

## Where a rewrite enters the core

Phase 3 uses TermInterface.jl to connect the [expression fields](interface.md)
to SymbolicUtils.jl. The core visits maps, points and guarded quotients
in written order and calls the selected SymbolicUtils rule on each
eligible term until one replacement succeeds. Atoms are leaves and
composites expose their operation and ordered operands.
The atomic marker is never a call to the mathematical identity map.

1. Select a directed rule and the [relations](relations.md) in scope.
2. Match the expression. Repeated variables must match structurally,
   including the space, signature and declared properties of a named map.
3. Check the mathematical premises and [domain conditions](domains.md).
   A pattern match alone cannot authorize the rewrite.
4. Rebuild changed expressions through their mathematical constructors.
   Check membership and preserve established guarantees. An unchanged
   expression must retain its original space and declarations.
5. For equality substitution, return the result and any extended local
   relations together. Pass these relations to the next step explicitly.

Start with one directed rewrite at a time. This keeps the scope of
transferred facts visible without requiring proof search.

## Checks for the first implementation

| Input | Expected behavior |
| --- | --- |
| $a(AB)+b(BA)$ | Preserve factor order. No collection by default. |
| $C(iv)$ for a real-linear map on a complex vector space | Leave the scalar inside unless additional information permits moving it. |
| $a/a$ with unknown $a$ | Keep the original quotient and the requirement $a\ne 0$. |
| $C^\dagger AB$ with unitary $A,B$ and local $AB=C$ | Substitution returns $C^\dagger C$ and local unitarity of $C$. A second step yields $I$. |

The quotient requires a check **before** handing an operation to scalar
arithmetic that could cancel its operands. If the core receives only
an already simplified $1$, it cannot reconstruct the missing denominator.

[Back to the overview](../00_overview.md)
