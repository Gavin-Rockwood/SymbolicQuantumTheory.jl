# SymbolicQuantumTheory.jl redesign handoff

## Start here

**Basis selection.** See the [quantum roadmap](quantum/roadmap.md)
and [state families](quantum/state_families.md). Gavin chose
`ket(:ψ, H)` for a general ket on a Hilbert space. With an algebra
instance as the second argument, `ket(0, Qubit; basis=:z)` and
`ket((0,), Qubit; basis=:z)` both delegate to `Qubit.z(0)`.
The [Bell declaration](../examples/joint_measurement.ipynb) calls this
basis `z`. The [two-basis notebook](../examples/multiple_bases.ipynb)
also uses `x`. A bare tuple on a space denotes a general indexed ket.

**State families.** The [eigenfamilies notebook](../examples/eigenfamilies.ipynb)
uses `@observable` and `@eigenfamily` to demonstrate degeneracy.
`@family` supports labelled states with no implicit norm.
`@normalized` or `@orthonormal` supplies additional evidence.
Use `EigenFamily` to declare a spectrum for an existing composite
operator.

**Basis changes.** The [basis change notebook](../examples/basis_change.ipynb)
uses target rows and source columns. `with_overlaps` returns a new
algebra instance. `overlap_matrix` preserves unknown entries, while
`basis_change` and `change_basis` require a verified full transform.

**Operator matrices.** [Ordered bases](../examples/operator_matrices.ipynb)
set the output rows and input columns. For an infinite family, supply
finite labels, as in `operator_matrix(Charge.S, Charge.charge; labels=-2:2)`.
Use a tuple of ranges for independent axes and a vector of tuples for
specific combinations. The [charge cutoff](../examples/charge_cutoff.ipynb)
shows why the full product must act before the cutoff.

**Explicit transformations.** The [ordered algebra notebook](../examples/ordered_algebra.ipynb)
checks products and factorizations against exact matrices. Use `expand`,
`collect_coefficients`, `factor_left` and `factor_right` to choose each
operation. Use `substitute` with a scoped equation or `rewrite_once` with
a directed rule. Keep the returned relations for the next step.

**Ordering.** [Charge shift ordering](../examples/operator_ordering.ipynb)
uses `order_operators(expr, (S, N); trace=true)` to put the shift first.

**Indexed sums.** The [identity resolution example](../examples/identity_resolution.ipynb)
uses `resolution(z; trace=true)` to inspect the basis and labels.
`bound_sum` binds one or more indices. `expand` evaluates finite sums.
Infinite sums stay formal. An explicit finite selection of an orthonormal
family gives a projector.

**Traces and density operators.** See the [trace notebook](../examples/finite_trace.ipynb)
and [design notes](quantum/traces.md). Declare a scalar value with `@trace Z = 0`
inside `@algebra`. Use `tr(A)` for a full trace and `operator_matrix`
for an explicit cutoff. `density(ψ)` builds the projector of a normalized
ket. `density(ρ)` checks an operator for positivity and unit trace.
Inspect `density_conditions(ρ)` before adding justified assumptions and
equations to the local relations.

**Subsystems.** In [the Bell example](../examples/bell_reduction.ipynb),
`ptrace(ρ, b)` traces out the second qubit. Use a tuple to trace out several
systems. The exposed endpoints determine the support of each reduction.
An implicit identity on a traced system contributes its dimension.

**Documentation.** The [package guide](../docs/README.md) covers the
rebuild through finite coordinates and operator matrices (B). Keep it a
few features behind implementation. Use the notebooks and this plan for
newer work until the public API has settled. Keep the V1 material separate.
From the repository root, `sh docs/preview.sh` builds the guide with
DocumenterVitepress and serves it on the loopback interface. The build
uses an isolated [Julia project](../docs/Project.toml) and
[npm dependencies](../docs/package.json). Keep generated HTML out of git.

**Source organization.** The [source inventory](source_inventory.md)
tracks exports, shared helpers and include order. All five stages of
the [reorganization](source_inventory.md#organization-review) are complete.
[Shared expressions](../src/quantum/expressions/qexpr.jl) and
[algebra bindings](../src/quantum/algebras/algebras.jl) load with
[core](../src/core/core.jl) and the [interface](../src/quantum/interface.jl)
alone. [Canonical mechanics](../src/quantum/formalisms/canonical/canonical.jl)
owns the default expression constructor, system tracking, independent
factor comparison and [canonical rules](../src/quantum/formalisms/canonical/algebras/rules.jl).
[Finite label selection](../src/quantum/formalisms/canonical/states/finite_labels.jl)
and [table construction](../src/quantum/formalisms/canonical/representations/tables.jl)
now serve multiple operations. Each operation decides whether a selection
must be complete. [Automatic simplification](../src/quantum/formalisms/canonical/simplification/local.jl)
and [scalar contraction](../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl)
run independently of explicit expansion, rewriting, ordering and sums.
[Shared display](../src/display/display.jl) loads with core alone.
[Canonical display](../src/quantum/formalisms/canonical/display/display.jl)
adds Dirac notation, diagram labels and bound sums. The [quantum roadmap](quantum/roadmap.md#d-mixed-states-and-subsystems)
tracks the trace revision and subsystem work.

**Algebra-driven simplification.** Each `QAlgebra` now prepares its
[local rules](quantum/algebra_simplification.md) at construction. The
[short notebook](../examples/algebra_simplification.ipynb) uses a single
declaration in two instances and checks a ket action against `.core`.
Run `julia --project=. benchmark/joint_measurement.jl` to compare
construction, local actions, joint actions and scalar contractions.

**Joint measurements.** The [Bell state notebook](../examples/joint_measurement.ipynb)
shows how to measure one of two independent qubits. The
[short wrappers](quantum/hilbert_space_roadmap.md#short-wrappers)
use ordinary `QExpr` products for single and joint states. For example,
`squared_norm(ψ)` simplifies `ψ' * ψ`. Shared simplification and
property rules handle the mathematics.

The seven phases of the [implementation plan](implementation.md) cover
the single-system calculation. Start with the [Phase 7 notebooks](../examples/README.md#phase-7)
to try [flat quantum expressions](quantum/formalisms.md) and the
[canonical measurement calculation](quantum/hilbert_space_roadmap.md#first-calculation).
Use `generate_map` to inspect a full product and `interpret` to evaluate
a scalar path at one. Measurement retains both projected kets at their
original scale. A single-system result also records the projection law
and the Gram maps before and after simplification.

See [notebook display](core/maps/diagram_layout.md) for the distinction
between a map signature, `diagram(map)` for paths and
`structure_diagram(object)` for the structure of a map, space or point.

Gavin chose [map algebras](core/algebra/map_algebras.md) for local
composition and point rules. Maps can connect different spaces, as
in the section law. The [linear presentation](core/algebra/presentations.md)
is a separate proposal. Quantum expressions in `@algebra` select
[`QAlgebra{F}`](quantum/algebras_and_families.md#quantum-rules-on-a-fixed-system).
An `@algebra` declaration binds only its name in the caller. Access a
member as `Charge.N` or destructure explicitly in a local scope.
Declarations are [reusable by default](quantum/algebras_and_families.md#reusing-the-same-declaration).
For two transmons, start with `q1 = Charge(:q1)` and `q2 = Charge(:q2)`.
These are independent realizations. The [two-transmon notebook](../examples/tensor_actions.ipynb)
uses their existing maps, vectors and local rules to compute a coupling
entirely in core. Labelled factors keep their assignments in any insertion
order. The [quantum version](../examples/two_transmons.ipynb) uses
`*` for all products, including `q1.charge(2) * q2.charge(3)`. The
[endpoints](core/constructions/tensor_products.md#5-symbolic-endpoints)
of a partial product such as `q1.N * q2.charge(3)` describe the
remaining input and both outputs. This works without lifting maps
or completing Hilbert spaces. A many-body algebra can remain one system.
Use [`generate_map`](../examples/generate_map.ipynb) to construct a
single core map explicitly. Joint spaces use the physical spaces as
factor keys. The [tensor unit convention](core/constructions/tensor_products.md#7-generating-one-map)
accounts for the scalar ends of kets and bras.
The [core Hilbert tensor product](implementation.md#core-hilbert-tensor-products)
remains independent of symbolic measurements.
The [macro selection rules](quantum/algebras_and_families.md#how-the-macro-chooses-the-algebra)
cover the default quantum declaration, `@algebra Charge{CanonicalQuantumMechanics}`
and the equivalent in-block `@formalism CanonicalQuantumMechanics`.
Keep the canonical default in package assembly and the vocabulary in
the selected parser. Rules over existing objects retain inference
when no selector is supplied.
The [spin-½ example](../examples/spin_half.ipynb) shows the quantum
rules and the core map action. The [angular momentum example](../examples/angular_momentum.ipynb)
keeps both labels free in `jm(j, m)`. One set of operators acts on
states with different $j$ in the same space. Its `@basis` declaration
uses [parameterized rules](core/algebra/map_algebras.md#rules-with-parameters)
to evaluate `@eigen` and `@action` at the labels of the input ket.
Use the [oscillator](../examples/harmonic_oscillator.ipynb) to check
the formal adjoint pair at the vacuum. The [charge shift](../examples/charge_shift.ipynb)
uses an explicit unitarity assumption, an integer translation, and a
derived operator with an exact matrix element. The [domain notes](quantum/algebras_and_families.md#the-domain-of-the-charge-operator)
explain the additional data required to work beyond the finite span.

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
Subsystem reductions, dynamics and Fock spaces remain later work.
