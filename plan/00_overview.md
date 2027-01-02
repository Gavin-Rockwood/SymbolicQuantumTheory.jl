# SymbolicQuantumTheory — Mathematical overview

SymbolicQuantumTheory is a symbolic language for describing physical theories
in terms of spaces, maps, and relations between maps. The mathematical engine
checks whether maps compose and applies explicit rules for equalities.
Each physical formalism supplies its own objects,
interpretation, and additional laws.

The first milestone is deliberately small. Given $f:X\to Y$ and $g:Y\to Z$,
we should be able to form $g\circ f:X\to Z$ and reason about it without
choosing coordinates, evaluating either map, or assigning any physical meaning
to the spaces.

## Reading order

The mathematical core includes the symbolic foundations, algebra, and geometry.
Vector bundles bring the algebra and geometry branches together. The quantum
layer builds on this core and lives separately in `quantum/`.
The [source inventory](source_inventory.md) lists current files and exported
names. The [implementation plan](implementation.md) gives the build
order and acceptance tests for Sol agents. The
[next quantum milestones](quantum/roadmap.md) begin with
[state families and changes of basis](quantum/state_families.md).

| Topic | Notes in reading order |
| --- | --- |
| Symbolic foundations | [Shared interface and properties](core/interface.md) · [Structured spaces](core/structures.md) · [Spaces, points, and membership](core/spaces.md) |
| Maps and relations | [Function spaces and evaluation](core/maps/function_spaces.md) · [Maps](core/maps/maps.md) · [Composition](core/maps/composition.md) · [Relations and rewriting](core/relations.md) |
| Domain checks | [Conditional operations and restrictions](core/domains.md) |
| Symbolic integration | [Scalar arithmetic and rewriting](core/symbolic_integration.md) |
| Universal constructions | [Products](core/constructions/products.md) · [Pullbacks](core/constructions/pullbacks.md) · [Tensor products and local actions](core/constructions/tensor_products.md) |
| Algebra | [Map algebras](core/algebra/map_algebras.md) · [Algebraic structures](core/algebra/structures.md) · [Vector spaces and linear maps](core/algebra/vector_spaces.md) · [Linear map spaces](core/algebra/hom.md) · [Inner product spaces](core/algebra/inner_products.md) |
| Analysis | [Completeness and Hilbert spaces](core/algebra/hilbert_spaces.md) · [Bounded linear maps](core/algebra/bounded_maps.md) · [Dual spaces and adjoints](core/algebra/duals_and_adjoints.md) · [Operator properties](core/algebra/operator_properties.md) |
| Geometry | [Fiber bundles](core/geometry/fiber_bundles.md) · [Sections](core/geometry/sections.md) · [Vector bundles](core/geometry/vector_bundles.md) |
| Quantum layer | [Physical formalisms and quantum expressions](quantum/formalisms.md) · [Hilbert space roadmap](quantum/hilbert_space_roadmap.md) · [Proposed algebras and state families](quantum/algebras_and_families.md) |

## Review status

Steps 1–7 established structured spaces, declared map properties,
membership, function spaces, and [product evaluation](core/constructions/products.md).
Product points keep their factor order. A map's [signature](core/maps/maps.md)
groups input factors for argument-specific laws. Each constituent map's domain
determines which factors it receives. `AlgebraStructure` supplies the
operations and structural laws of an algebra. [Relations](core/relations.md)
collects assumptions, equations, and rules. Collections combine by union.
The transformation chooses the rewrite strategy. [Domain requirements](core/domains.md)
are recovered recursively from the expression and its operands.

[Step 8 — Consistency review](consistency_review.md) checked the design
against examples from algebra, geometry, and quantum mechanics.
[Simplification](core/relations.md) preserves membership in the required
space, domain conditions and established mathematical properties. A
replacement can retain a more specific space.

Primitive points and maps have [structural identity](core/interface.md)
determined by their name, distinguished space and set of declared
properties. Primitive maps additionally require matching signatures.
Constructors choose result spaces.
Composition carries over [listed shared properties](core/maps/composition_properties.md)
without proof search. Naming a composite preserves its guarantees.
Equality substitution returns the rewritten expression and an extended
collection of local relations carrying any transferred properties.

[Native Symbolics scalars](core/symbolic_integration.md) can serve
directly as coefficients. Use `Point` when a scalar needs an explicit
space, declarations or a record of the map evaluation that produced it.

## Dependencies

~~~mermaid
flowchart TD
    I[Shared interface] --> S[Structures and spaces]
    S --> P[Points and membership]
    S --> F[Function spaces]
    F --> M[Maps]
    M --> C[Composition and evaluation]
    P --> C
    C --> R[Relations]
    R --> U[Products and pullbacks]
    U --> A[Algebra and linear maps]
    U --> G[Bundles and sections]
    A --> V[Vector bundles]
    G --> V
    A --> H[Hilbert spaces and adjoints]
    H --> Q[Canonical quantum mechanics]
    V --> B[Quantum systems over a base space]
    Q --> B
~~~

## The common core

| Object or operation | Meaning |
| --- | --- |
| Space $X$ | Bare primitive spaces agree by name. [Structured spaces](core/structures.md) must also agree on structure data and declared properties. |
| Point $x\in X$ | A symbolic object that records the space it belongs to. |
| Map $f:X\to Y$ | A symbolic arrow with a specified domain and codomain. |
| Evaluation $f(x)$ | An element of $Y$, represented by a map when $Y$ is a function space. |
| Identity $\mathrm{id}_X$ | The distinguished map $X\to X$ that leaves compositions unchanged. |
| Composition $g\circ f$ | Apply $f$ first, then $g$. The codomain of $f$ must equal the domain of $g$. |

Both points and maps record their space of origin in `.space`. A map
draws its domain and codomain from its [function space](core/maps/function_spaces.md).
An evaluation defaults to the map's codomain for its result space.
Identity evaluation returns the argument with its own space intact.

For composable maps $f:X\to Y$, $g:Y\to Z$, and $h:Z\to W$, the core laws are

$$
h\circ(g\circ f)=(h\circ g)\circ f,
\qquad
\mathrm{id}_Y\circ f=f=f\circ\mathrm{id}_X.
$$

These are the axioms of a category. An isomorphism $u:Y\to Y'$ does not make
$Y$ and $Y'$ equal. If $k:Y'\to Z$, the well-defined composite is
$k\circ u\circ f$. Keeping $u$ visible matters when it represents a change
of coordinates or basis.

### A shared expression convention

Each symbolic mathematical object keeps its mathematical name, such as
`Space` or `Map`. Two fields describe how the object was formed. The
`.method` field gives the operation and `.arguments` holds its operands
in order. An atomic object uses `identity` with a single stored value.
A constructed object can refer to other symbolic objects as operands.
The third shared field, `.properties`, records immutable declarations
about the object. The [shared interface](core/interface.md) separates
these declarations from the structures that supply operations.

For example, composing two maps produces a `Map` whose operands are the
original maps. The quantum layer uses the same convention in `QExpr` and
adds the formalism needed to interpret quantum operations.

## Diagrams in the notes, documentation, and package

In a **map diagram**, the vertices are spaces and the arrows are maps.
Read a path in the direction of its arrows. A **commutative diagram**
asserts that the indicated paths with the same endpoints give equal maps.
The equation beside each such diagram states exactly which paths agree.
A **function diagram** can also show what happens to individual points
using $\mapsto$. The roadmap arrows indicate dependencies.

Introduce each construction with a labeled diagram of its inputs and
show how the result fits into it. Use the same symbols in the diagram,
the defining equations, and the examples. When compact notation hides
data, show which labels appear in `.arguments` and how to recover the
others. The [pullback](core/constructions/pullbacks.md) illustrates this convention.

For a new law, draw the paths it equates and write out the equation.
For an operation on points, trace a concrete input through the maps.
Use these conventions in the planning notes and future user documentation.

The [map diagrams notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/map_diagrams.ipynb) uses
the package's LaTeX display. A composite such as `g ∘ f` displays
as $g\circ f\colon X\to Z$. Use `diagram(g ∘ f)` for the path
through $Y$ in application order. The path follows the written
operands so that explicit identities and repeated spaces stay visible.
`diagram(g ∘ f, x)` shows the input and each successive image beneath
the spaces. For a quantum expression, `diagram(expr)` generates
the core map before drawing its path.

`diagram(a, b)` compares maps with the same endpoints. Two paths of
two arrows each form a square. A caption gives the comparison's status.

| Call | Meaning |
| --- | --- |
| `diagram(a, b)` | Ask whether the paths agree. An unresolved equality is marked open. |
| `diagram(a, b; relations=R)` | Check using the equations and assumptions in the local scope. |
| `diagram(Equation(a, b))` | Show the supplied assertion as assumed unless already derived or contradicted. |
| `diagram(pullback(f, g))` | Draw the projections and defining maps with their derived equality. |

Drawing two paths introduces no relation. An explicit contradiction
is marked with $\ne$. Reusing a space at two vertices leaves its identity
unchanged.

### Reading a structural diagram

For `q1 = Charge(:q1)`, the object labelled $\mathcal H_{\mathrm{q1}}$
is the space `q1.space`. Its label identifies a system. Its structure
determines the mathematical notation. The [structure notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/diagram_structure.ipynb)
uses `structure_diagram(generate_map(q1.N))` to inspect the operator
and `structure_diagram(q1.space)` to start with the space. The
[layout plan](core/maps/diagram_layout.md) describes how `depth` controls
expansion and `properties=true` shows guarantees. An operator declaration alone
does not establish self-adjointness, unitarity or boundedness.

For a linear map $f:V\to W$ over $K$, the two linearity squares express
the following equations.

| Diagram | Equality |
| --- | --- |
| `diagram(f; law=:addition)` | $+_W\circ(f\times f)=f\circ +_V$ |
| `diagram(f; law=:scalar_multiplication)` | $\mu_W\circ(\operatorname{id}_K\times f)=f\circ\mu_V$ |

Each side is a path of core maps. A law diagram checks the linearity
of the map in the supplied scope. It adds no equation to that scope.
The same diagram can be drawn using MathJax or exported with `tikz`.

## A first consistency check

The [section law](core/geometry/sections.md) gives a first test of the core. It
implies $\pi\circ s\circ f=f$ for every $f:X\to M$ while leaving
$s\circ\pi$ as a potentially nontrivial endomorphism of $E$.

**Long-term goal.** Support symbolic theorem proving using the same
mathematical objects. The initial engine only needs to look up declarations
and apply explicit rewrite rules. Prover design is deferred.
