# SymbolicQuantumTheory.jl redesign handoff

## Start here

The seven phases of the [implementation plan](implementation.md) cover
the single-system calculation. Start with the [Phase 7 notebooks](../examples/README.md#phase-7)
to try [flat quantum expressions](quantum/formalisms.md) and the
[canonical measurement calculation](quantum/hilbert_space_roadmap.md#first-calculation).
Use `interpret_map` to inspect a full product and `interpret` to evaluate
a scalar path at one. The measurement result retains the projected ket,
the projection law, and the Gram maps before and after simplification.

Gavin chose [map algebras](core/algebra/map_algebras.md) for local
composition and point rules. Maps can connect different spaces, as
in the section law. The [linear presentation](core/algebra/presentations.md)
is a separate proposal. Quantum expressions in `@algebra` select
[`QAlgebra{F}`](quantum/algebras_and_families.md#quantum-rules-on-a-fixed-system).
The [spin-½ example](../examples/spin_half.ipynb) shows the quantum
rules and the core map action. The [angular momentum example](../examples/angular_momentum.ipynb)
keeps both labels free in `jm(j, m)`. One set of operators acts on
states with different $j$ in the same space. Its `@basis` declaration
uses [parameterized rules](core/algebra/map_algebras.md#rules-with-parameters)
to evaluate `@eigen` and `@action` at the labels of the input ket.

Keep adding short, runnable Julia notebooks to [examples/](../examples/README.md)
as each phase introduces new operations. Update the index and run the
examples against the active package.

**Coding assignments.** Use Sol agents for all coding tasks throughout
the project, including implementation, tests, bug fixes and refactoring.
The coordinating agent handles planning, task assignment and review.

The working tree already contains substantial changes outside the plan.
Leave those changes alone. The current notes describe the intended design.

The [implementation plan](implementation.md) gives Sol agents the proposed
source hierarchy, seven phases and acceptance tests.

Start with the [overview](00_overview.md), then read the
[shared interface](core/interface.md), [operator properties](core/algebra/operator_properties.md)
and [Hilbert space roadmap](quantum/hilbert_space_roadmap.md).
The [consistency review](consistency_review.md) records earlier decisions.
The [quantum formalisms note](quantum/formalisms.md) carries forward
Gavin's original idea for typed quantum expressions.

Gavin prefers short exchanges, one design decision at a time. Give a
concrete mathematical example and a recommendation. Record agreed
decisions in the relevant notes. Include labeled diagrams and equations
where they clarify a construction. Check math rendering and relative links.

## Where the conversation stopped

Gavin chose [operation maps constructed on demand](core/structures.md#constructing-operation-maps-on-demand).
He also chose [canonical property propagation](core/maps/composition_properties.md#propagation-through-a-chain).
Keep the written composition tree and use its ordered factors for the
same guarantees under reassociation.

Gavin chose context-aware `satisfies` queries for [enclosing expressions](core/relations.md#preserving-guarantees-of-enclosing-expressions).
Constructors and `hasprop` remain independent of local facts.

Gavin chose [flat quantum expressions](quantum/formalisms.md#associative-quantum-expressions)
and interpretation of the complete product. Gavin also approved
[normalizing declarations](core/interface.md#normalizing-map-declarations)
for `Unitary()` and `OrthogonalProjection()`. Store the two components
of each. Use `hasprop` for stored entries and `satisfies` for the full
classification. Gavin kept the yes/no measurement as the first milestone
and chose [ket normalization](quantum/formalisms.md#normalized-kets) as
shorthand for isometry. He chose a [symbolic adjoint](core/algebra/duals_and_adjoints.md#from-a-map-to-its-adjoint)
with explicit pairing choices when needed. Expand through Riesz only
on request.

## Decisions to preserve

- **Architecture.** Build a symbolic math engine from spaces, maps and
  composition. Algebra and geometry, including bundles, belong in the
  core. Quantum formalisms interpret those objects in a separate layer.
  A future proof engine is a goal. Current scope is explicit rules and
  local checks sufficient for quantum mechanics.
- **Identity.** No UUIDs. Bare primitive spaces agree by name. Structured
  spaces compare underlying space, structure data and declared properties.
  Independent declaration order is irrelevant. Named points compare
  name, distinguished space and declared property set. Primitive maps
  additionally compare their full [signature](core/maps/maps.md).
  Additional membership leaves the distinguished space intact.
- **Structure.** Use abstract subtyping for genuine specialization and
  tuples for independent structures. Select tuple components by query
  before dispatch. A Hilbert space is an inner product space complete
  in its induced metric. Finite dimension over the reals or complexes
  establishes this automatically.
- **Maps.** Endpoints come from the distinguished function space.
  Parentheses mean evaluation, including map-valued arguments. Use
  $g\circ f$ for composition. Identity evaluation returns its input.
  Identity composition creates a new map preserving the other operand's
  space, signature and declarations. Cartesian products flatten in order.
  A map declared by endpoints alone has one unmarked slot for its whole
  domain, including a product domain. An explicit signature groups
  factors into slots and records the field and indices
  of linear and conjugate-linear slots. Caller grouping changes none of this.
- **Construction and rewriting.** Constructors select the result space.
  [Composition](core/maps/composition_properties.md) carries only listed
  shared properties with compatible parameters. Naming $C:=AB$ preserves
  the product's guarantees. Substituting an independently declared $C$
  using a local equality returns the new expression and extended
  [Relations](core/relations.md). Never mutate $C$ or the original
  relations. Preserve membership and [domain conditions](core/domains.md).
- **Scalar backend.** Use native Symbolics.jl scalars and SymbolicUtils.jl
  rewriting. The core checks mathematical validity and keeps factor
  order. TermInterface.jl provides the [bridge](core/symbolic_integration.md).
- **Quantum layer.** Keep `QExpr{F}` parameterized only by formalism.
  Atoms use `.method = identity` and `.arguments = (value,)`. A composite
  flattens nested sums and products of the same operation in written
  order. Interpret the whole product before converting an overlap to
  a scalar. Canonical roles come from the
  distinguished spaces `Kets(H)`, `Bras(H)` and `Operators(H)`. The same
  endpoints can describe all three when $H=\mathbb C$. The tensor unit
  is $\mathbb C$. Recover a vector from its ket by evaluating at $1$.
- **Analysis.** The inner product is linear in its second slot. Bras
  use the continuous dual. [Riesz](core/algebra/duals_and_adjoints.md)
  is conjugate-linear, while precomposition $A'(\ell)=\ell\circ A$
  is linear. `Operators(H)` uses complex-linear endomorphisms on all
  of $H$. `Bounded()` and `Bounded(M)` are optional. Keep restricted
  domains explicit and guard adjoint identities accordingly.

## First milestone

The [roadmap](quantum/hilbert_space_roadmap.md#first-calculation) traces
unitary evolution followed by a measurement with projection $P$.

$$
p=\langle\psi|U^\dagger P U|\psi\rangle
=\|P U\psi(1)\|^2.
$$

The Born rule supplies the physical interpretation. The core supplies
the equalities. Check $P=0$, $P=I$, the complementary outcome $I-P$,
and global phase invariance. Use $P=I/2$ as a negative test for the
projection rewrite. These checks run in [the measurement integration tests](../test/integration/measurement.jl).

The [build order](implementation.md#build-order) separates the geometry
branch from this calculation. Mixed-formalism expressions can wait.
Tensor products, mixed states, dynamics and Fock spaces follow the
single-system milestone.
