# Shared interface and properties

Every symbolic mathematical object records its construction and its
declared properties. Four questions organize the interface.

| Query | Question |
| --- | --- |
| `hasstructure` | Which mathematical data and operations are available? |
| `hasprop` | Has this property been explicitly declared for these parameters? |
| `belongs` | Does an object meet the membership requirements of a space? |
| `satisfies` | Do the structures, defining laws, declarations and supplied local facts establish the requested property or classification? |

## Shared fields

- `.method` records the construction operation, or `identity` for an atom.
- `.arguments` holds the ordered operands, or the single atomic value.
- `.properties` holds an immutable collection of declarations, empty by default.

| Object | Additional information |
| --- | --- |
| `Space{S}` | Underlying space and structure data, with `S` identifying the available kinds |
| `Point` | `.space` records the space in which the point was constructed |
| `Map` | `.space` records the function space from which `.domain` and `.codomain` are derived |
| `Structure` | Defining data used to [construct operation maps on demand](structures.md#constructing-operation-maps-on-demand) |
| `Property` | Predicate and parameters needed to interpret it |

Abstract structure kinds support [inheritance and composition](structures.md).
The actual data distinguish two choices of the same kind. For example,
normalization of a point must refer to a particular inner product when
several are available. A declaration relative to one pairing does not
transfer to another.

## Structural identity of named points and maps

Within each kind, compare the name, distinguished space and set of
declared properties. For primitive maps also compare the full
[argument signature](maps/maps.md). Compare each predicate together with its parameters.
Declaration order and repeated entries have no effect. For example,
real linearity and complex linearity are distinct declarations.

Only declarations stored in `.properties` enter this part of the comparison.
Do not expand implied facts or consult local [relations](relations.md).
An additional membership established by a query leaves the object intact.
Two structurally distinct symbols can still denote equal mathematical values.

## Named classifications

A classification is a reusable checklist. It can combine structures
with conditions on their operations without creating another subtype.

| Classification | Required data | Required conditions |
| --- | --- | --- |
| Abelian group | Group | Its operation is commutative |
| [Hilbert space](algebra/hilbert_spaces.md) | Real or complex inner product space | Complete in the induced metric |
| Topological vector space | Vector space over a topological field and a topology on the space | Addition and scalar multiplication are continuous in the specified topologies |
| Unitary map | Map between complex inner product spaces | Complex linear, inner-product preserving, and surjective |

Every finite-dimensional real or complex inner product space qualifies
automatically. Otherwise the check needs evidence of completeness in
the induced metric. Completeness in an unrelated metric alone is insufficient.

## Normalizing map declarations

**Decision.** Accept two [operator classifications](algebra/operator_properties.md)
as declaration shorthand. Expand them before storing properties, comparing
symbols or computing hashes.

| Declaration | Stored components |
| --- | --- |
| `Unitary()` | `Isometry()`, `Coisometry()` |
| `OrthogonalProjection()` | `SelfAdjoint()`, `Idempotent()` |

Check the required map type and retain the selected structures on each
component that uses them. Remove duplicate entries after expansion.
For the same name, space, signature and pairing choices, declaring
`Unitary()` gives the same symbol as declaring both components in either
order. Adding a redundant `Isometry()` leaves the symbol unchanged.
Only explicit shorthand expands here. Deductions and local assumptions
stay outside structural identity.

For a map $U$ declared with `Unitary()`, both component lookups succeed.
`hasprop(U, Unitary())` is false because the stored set contains only
the components. Use `satisfies(U, Unitary())` to check the classification.
The same distinction applies to orthogonal projections.

## Scope of a query

Declaration lookup and classification answer different questions.
An explicit commutativity declaration can be absent even though
the vector space laws already guarantee commutative addition.
A classification can check those defining laws directly.

**Decision.** `satisfies(x, property, R)` can use assumptions in the
supplied [relations](relations.md). Check direct evidence for the whole
expression first. For a composite map, a query can also apply the
[fixed composition rules](maps/composition_properties.md#propagation-through-a-chain)
using the same collection for each factor. Omitting `R` excludes local
facts. Neither form changes the expression or its declarations.

An unmet check leaves the classification unestablished. The query uses
fixed checklists and propagation rules without searching equations for
possible substitutions.

## Declared properties of maps

Keep one `Map` type for primitive and composite maps. A space supplies
operations through its [structure](structures.md). A map can
declare which of those operations it preserves.

Each map carries an immutable collection of declared properties in
`.properties`, empty by default. Each entry names a predicate and any
parameters needed to interpret it. The enclosing map is the subject,
so the entry need not refer back to the map.

For example, declare complex conjugation on $\mathbb{C}$ to be linear
over $\mathbb{R}$. The field is part of the declaration.

| Query | Lookup result | Consequence |
| --- | --- | --- |
| Is real linearity declared? | Yes | A real scalar may pass through the map. |
| Is complex linearity declared? | No | This lookup gives no license to move a complex scalar through the map. |

A negative lookup means **undeclared**. It proves nothing about whether
the property holds. A rewrite that needs a missing declaration leaves
the expression unchanged unless another explicit rule applies.

The [function space](maps/function_spaces.md) supplies its own guarantees.
For example, a member of a space of linear maps is linear even when its
own `.properties` is empty. A declaration lookup checks only that collection.
A check for linearity can also use the space's defining requirements.

A constructor selects the result space. Composition also records
[shared properties preserved by composition](maps/composition_properties.md)
from a fixed list. General inference from the operands is outside the
initial scope. [Equality substitution](relations.md) can return an
extended collection of local facts. Subsequent rewrites can consult
that collection while `hasprop` continues to check declarations alone.

## Future direction — theorem proving

Eventually we want to ask whether a proposition follows from declarations,
[relations](relations.md), and local assumptions. For example, a future
prover could use a commutation relation to establish that the product
of two Hermitian matrices is Hermitian.

Keep declaration lookup distinct from that future question. The initial
design needs no proof search, inference engine, global registry, or proof cache.

[Back to the overview](../00_overview.md)
