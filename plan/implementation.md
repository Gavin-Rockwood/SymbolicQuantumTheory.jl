# Implementation plan for SymbolicQuantumTheory.jl

Prioritize [effective gate processes for live sequence prediction](quantum/qd_sequences.md).
The [QD dynamics review](quantum/qd_dynamics.md) gives the underlying methods.

## Canonical simplifier

- [x] **Canonical simplifier, stages 0–2.** The shared context and rule
  scheduler handle [both review examples](quantum/simplifier_rebuild.md#findings)
  in one call. See the [implementation record](quantum/simplifier_implementation.md#implementation-record).
- [x] **Contract before expansion.** The
  [stage 3 traversal](quantum/simplifier_implementation.md#stage-3-implementation)
  reduces independent sums separately and preserves correlations within each summand.
- [x] **Scoped actions and traces.** [Stage 4](quantum/simplifier_implementation.md#stage-4-implementation)
  checks local rule premises and streams trace components.
- [x] **Retire superseded helpers.** [Stage 5](quantum/simplifier_implementation.md#stage-5-implementation)
  removes the old walkers and verifies the [public API and performance](quantum/simplifier_implementation.md#stage-5-verification).

## Next many-body feature

- [x] **F2a. Indexed relations on one Hilbert space.** The
  [scoped rules](quantum/many_body.md#declarations-and-evaluation) handle
  [local spin commutators](../docs/examples/indexed-spins.md) and
  [guarded operator words](../docs/guide/rewriting.md#Use-a-guarded-relation).
- [x] **F2b. Index domains.** The [hopping example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/indexed_sums.ipynb)
  uses separate site and spin labels in one held sum.
- [x] **F2c. Occupation models.** The [multiparticle example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiparticle.ipynb)
  varies the exchange phase and local cap independently.
- [x] **F2d. Sector selections.** The [sector notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/occupation_sectors.ipynb)
  shows how [fixed totals and rectangular blocks](quantum/many_body.md#occupation-representations-and-sectors)
  preserve intermediate states. The [cutoff calculation](../docs/examples/occupation-sectors.md#See-the-cutoff-in-a-commutator)
  distinguishes a total cutoff from a local cap.
- [x] **F2e. Braid words.** The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/braid_words.ipynb)
  checks inverse cancellation, distant crossings and adjacent triples.
- [ ] **Core presentations and actions (paused).** Revisit the [draft design](core/algebra/presentations.md#acceptance-checks-for-the-first-implementation)
  for a group, two representations and their linear extensions.
- [ ] **F2f. Fusion states.** Give braid operators an action on
  [fusion channels](quantum/many_body.md#a-representation-on-fusion-states).
- [ ] **F2g. Lattice geometry.** Follow the [delivery order](quantum/many_body.md#delivery-order).
  Keep spatial data out of the rules for indexed operators.

## Working conventions

**Coding assignments.** Assign all
coding tasks to Sol agents across every phase and the geometry branch.
This includes test code, fixes and refactors. The coordinating agent
plans the work and reviews the results.

**Symbolics integration.** When extending a public Symbolics function,
import it, add methods for SQT types and re-export that same function.
Check both import orders in the [integration tests](../test/core/symbolic/integration.jl).
See [shared functions](core/symbolic_integration.md#sharing-functions-with-symbolics).

**Quantum execution contract.** Every method defined or extended under
`src/quantum/` follows the [quantum execution contract](quantum/formalisms.md#quantum-execution-contract).
Validate algebra rules at declaration time. Ordinary expression operations
use their attached rules, endpoints and scoped facts. Reserve formal map
construction for declaration checks and explicit requests for realization.
Keep an unresolved expression or condition when local evidence runs out.
Canonical expressions now use [atoms](../src/quantum/formalisms/canonical/atoms.jl)
for ordinary states and operators. The [canonical runtime](../src/quantum/formalisms/canonical/runtime.jl)
supplies local evidence for simplification and validation.
[Many-body modes and lattices](quantum/roadmap.md#f-many-body-systems)
now support sparse occupation states and held sums over site indices.
The [coupler Hamiltonian](../demos/two_qubit_one_coupler.ipynb) uses
[shared coefficients](quantum/roadmap.md#shared-scalar-coefficients)
to show each interaction strength once.
Defer the proposed field theory tests in the
[expression migration](quantum/expression_runtime.md#delivery-order).

**Documentation.** A separate Sol agent maintains the [package guide](../docs/index.md).
The [documentation rebuild plan](documentation.md) maps the notebooks to
articles under Usage Guide, Core and Examples. Start opens the first
lesson in the Usage Guide. The site title returns to the homepage.
Apply the [teaching guidelines](documentation.md#how-every-article-should-teach)
to every article, including mathematical background and research examples.
Keep the guide a few features behind the implementation so readers can
rely on the examples. The guide covers operator functions, symbolic sums,
subsystem reductions, frame changes, rotating-wave approximations and
Schrieffer–Wolff transformations. Continue to add short notebooks when
implementing new features.

The seven phases lead to one basis-independent calculation.
For a normalized ket
$\psi$, a unitary $U$ and an orthogonal projection $P$, derive

$$
p=(\psi^\dagger\circ U^\dagger\circ P\circ U\circ\psi)(1)
  =\|PU\psi(1)\|^2.
$$

The core establishes the equality. Canonical quantum mechanics supplies
the interpretation as a yes-outcome probability. The [design notes](00_overview.md)
define the mathematical behavior. The file layout and test organization
below are proposals. The checkboxes describe work to verify during implementation.

## Rebuild status

The [E5 implementation plan](quantum/perturbation_implementation.md)
records how indexed eigenstates, spectral sums and degenerate perturbation
theory were implemented and checked.

Phases 1–7, [map algebras](#map-algebras), the [quantum wrapper](#quantum-algebras),
algebraic tensor products, [joint symbolic expressions](#tensor-products-and-local-actions),
[joint map generation](#joint-map-generation), [map diagrams](#map-diagrams),
[joint quantum measurements](#joint-quantum-measurements) and
[algebra-driven simplification](#algebra-driven-simplification) are complete.
[Hilbert tensor completion](#core-hilbert-tensor-products) remains separate work.

The [state families milestone](quantum/state_families.md) adds
general kets, multiple bases and independent spectral declarations.
[Canonical adjoints](quantum/formalisms.md#canonical-adjoints) propagate
through full-domain sums and products by default. The
[charge example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_shift.ipynb) shows how to hold
a composite adjoint with `adjoint(ψ; auto=false)`.
Finite representations support basis changes and operator matrices
on selected states. Indexed sums and identity resolutions support
[basis-independent traces, density operators and subsystem reductions](quantum/traces.md).
The [mixed-state statistics notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/mixed_state_statistics.ipynb)
compares Bell and mixture purities and entropies. The first
[Hamiltonian transformations](quantum/hamiltonian_transformations.md)
support explicit and rotating frames, rotating-wave approximations,
time-dependent generators and static and harmonic Schrieffer–Wolff
transformations through fourth order. The finite
and algebraic solvers use the same expansion by parameter degree.
For an [exact moving frame](quantum/commutator_closure.md#where-the-generator-derivative-enters),
`frame_transform(H; generator=S, time=t)` verifies that $S$ commutes
with its derivative before adding the correction $i\hbar\dot S$.

The [operator functions notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_functions.ipynb)
starts with an exact eigenstate action for a symbolic cosine. It then
selects a cosine inside a sum and compares replacing it with its Taylor
polynomial to setting it to zero. Keep each function and its coefficient
rule together in [operator_functions](../src/quantum/formalisms/canonical/operator_functions/).
Ordinary distribution stays separate from truncation.

All 5,264 assertions passed across three groups of test files on Julia
1.13.2 with `-O0`. The method ambiguity check found no ambiguities.
The [runtime benchmark](../benchmark/expression_runtime.jl) recorded zero
backend calls for each of the 22 symbolic samples.
All 58 [example notebooks](../examples/README.md) pass format validation.
The [closure example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/commutator_closure.ipynb) demonstrates
how to inspect a Pauli commutator matrix, rotate an operator and
compare displacement with squeezing without resolving a basis. The
[recurrence solver](quantum/commutator_closure.md#what-phase-3-verifies)
can follow sums through cancellation and uses local nonzero facts
when a formula needs division.
The [exact scalar notes](core/exact_scalars.md#collecting-reciprocal-square-roots)
show how to simplify a transition energy in one call using local
positivity assumptions. Tests cover signed differences of joint matrix
elements, independent oscillator coefficients and [general powers on
positive bases](core/exact_scalars.md#positive-bases-and-powers).
The two-qubit calculation keeps the direct and coupler contributions
in the qubit coupling while cancelling shared fractional powers in
the qubit–coupler terms.
The [substitution notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/substitution.ipynb) replaces an
operator throughout a Hamiltonian and moves an operator and its input
ket to another oscillator in one call.
The [harmonic oscillator notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/harmonic_oscillator.ipynb)
uses `@derived N = a' * a` and declares the raising action on Fock states.
These basis rules leave boundedness of `a` open.
The [coherent state notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/coherent_states.ipynb)
declares a unitary displacement family and identifies its vacuum with
the Fock vacuum. It checks the phase of two successive displacements.
The [symbolic sum](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/identity_resolution.ipynb),
[core trace](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/core_trace.ipynb), [quantum trace](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/finite_trace.ipynb)
and [Bell reduction](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bell_reduction.ipynb)
notebooks ran in fresh Julia kernels. The Bell example shows which
qubit survives the partial trace and how `simplify` reduces the two
equally weighted projectors to half the identity. The statistics,
frame and dispersive pair examples also ran in fresh kernels, along with
the [generator](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/generator_frames.ipynb),
[algebraic exchange](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebraic_exchange.ipynb),
[retained exchange](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/retained_exchange.ipynb),
[rotating frame and RWA](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/rotating_frame_rwa.ipynb),
[driven SW](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/driven_sw.ipynb) and
[Kerr shifts](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/dispersive_kerr.ipynb) examples.
The [two-qubit tunable coupler study](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/flux_tunable_transmon.ipynb)
checks the exchange cancellation against a multilevel calculation.
The [package guide](../docs/index.md) has 44 articles across the
Usage Guide, Core and Examples. [Boson and fermion modes](../docs/guide/many-body.md)
introduces site sums. [Lattice hopping](../docs/examples/lattice-hopping.md)
compares an open chain with a ring. [Four further examples](../docs/examples/index.md#many-body-systems-and-exchange)
cover sector projections, anyon phases, braid words and Fibonacci braids.
Each article runs independently. The
[VitePress build](../docs/make.jl) uses an isolated Julia project and npm. See the
[local preview instructions](../docs/README.md#build-and-preview-locally).
The map algebra, spin-½, angular momentum, oscillator and charge
notebooks ran in fresh Julia 1.13 kernels. The two-transmon examples
also ran in fresh kernels. They cover [explicit core maps](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/tensor_actions.ipynb),
[joint quantum expressions](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/two_transmons.ipynb) and
[map generation](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/generate_map.ipynb). The [Bell state
notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/joint_measurement.ipynb) checks both projected norms
and the effect of flipping one qubit on the joint expectation.
The [two-basis example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiple_bases.ipynb) checks that
`Z` flips `x(0)` and fixes `z(0)` on the same qubit.
The [eigenfamilies notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/eigenfamilies.ipynb) ran in a
fresh Julia kernel. Its examples check degenerate overlaps, local
equations and a standalone eigenvalue law.
The [basis change notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/basis_change.ipynb) verifies
conjugate overlaps and an exact round trip between `y` and `z` coordinates.
The [operator matrices](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_matrices.ipynb) and
[charge cutoff](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_cutoff.ipynb) examples cover tensor
ordering and the effect of truncating the charge shift.
The [ordered algebra notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/ordered_algebra.ipynb) compares
symbolic expansion and factorization with exact matrices.
The [operator ordering notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_ordering.ipynb)
checks a sequence of charge exchanges, reports an unresolved pair,
normal orders a bosonic product using `@order a' a`, shows how to substitute
an integer for a symbolic exponent and selects
whole summands with `keep_only` and `set_zero(...; exact=true)`.
The [identity resolution notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/identity_resolution.ipynb)
ran in a fresh Julia kernel. It checks a finite basis insertion and an
explicit charge projection. All five centered equations passed MathJax rendering.
The [map diagrams](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/map_diagrams.ipynb),
[charge structure](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/diagram_structure.ipynb) and
[shared spaces](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/structure_graphs.ipynb) notebooks ran
in fresh Julia 1.13 kernels. Their outputs include four native Mermaid
graphs and one SVG compiled from TikZ-cd. MathJax rendered all nine
LaTeX outputs.

- The package retains its UUID. Mathematical objects use structural identity.
- The test runner includes `test/core/maps/composition.jl` and
  `test/core/maps/evaluation.jl` alongside the original space tests.
- Use `V1/` as reference material. Leave its source, tests and examples
  outside the new package's include tree.

## Build order

~~~mermaid
flowchart TD
    P1["1 · Spaces and structures"] --> P2["2 · Maps and evaluation"]
    P2 --> P3["3 · Relations and guarded rewrites"]
    P3 --> P4["4 · Products and pullbacks"]
    P4 --> P5["5 · Algebra and linear maps"]
    P5 --> P6["6 · Hilbert spaces and adjoints"]
    P6 --> P7["7 · Canonical measurement"]
    P5 --> T["Tensor products and local actions"]
    T --> H["Hilbert tensor products"]
    P6 --> H
    P7 --> C["Symbolic endpoints for independent systems"]
    C --> N["Squared norms and expectations via QExpr"]
    C --> E["Scoped evidence for joint expressions"]
    N --> J["Joint quantum measurements"]
    E --> J
    J --> S["Algebra-driven simplification"]
    T --> R["Compare the two-transmon results"]
    C --> R
    T --> U["Tensor unit identification"]
    U --> M["Joint map generation"]
    C --> M
    P4 --> G["Fiber bundles and sections"]
    G --> V["Vector bundles"]
    P5 --> V
~~~

Keep dependencies one-way. Core files never import quantum roles.
Later phases add methods for earlier queries and constructors. For
example, phase 2 defines the signature representation, phase 4 checks
product blocks, and phase 6 supplies the inner product's slot laws.
This lets the first map tests run without a field or a product space.

## Proposed source layout

For the current tree, public entry points and completed reorganization,
see the [source inventory](source_inventory.md).

Paths below are relative to `src/`. Each row gives the files to introduce
in that phase, in suggested include order. Use `SymbolicQuantumTheory.jl`
as the module entry point. The directories group related definitions.

| Phase | Directory | Julia files |
| --- | --- | --- |
| 1 | `core/` | `core.jl`, `interface.jl`, `properties.jl`, `structures.jl`, `spaces.jl` |
| 2 | `core/` | `points.jl`, `membership.jl` |
| 2 | `core/maps/` | `function_spaces.jl`, `signatures.jl`, `maps.jl`, `evaluation.jl`, `composition_properties.jl`, `composition.jl` |
| 3 | `core/` | `relations.jl`, `domains.jl`, `rewriting.jl` |
| 3 | `core/symbolic/` | `scalars.jl`, `exact.jl`, `numerical.jl`, `terminterface.jl`, `rules.jl` |
| 4 | `core/constructions/` | `products.jl`, `pullbacks.jl` |
| 5 | `core/algebra/` | `structures.jl`, `vector_spaces.jl`, `hom.jl`, `operations.jl` |
| 6 | `core/algebra/` | `inner_products.jl`, `hilbert_spaces.jl`, `bounded_maps.jl`, `duals.jl`, `adjoints.jl`, `operator_properties.jl` |
| Formal traces, keyed partial traces and finite basis evaluation | `core/algebra/` | `trace.jl` |
| 7 | `quantum/` | `interface.jl`, `expressions/qexpr.jl` |
| 7 | `quantum/formalisms/canonical/` | `canonical.jl`, `spaces.jl`, `adjoints.jl`, `products.jl`, `expressions.jl`, `measurements.jl` |
| Independent systems | `quantum/formalisms/canonical/` | `endpoints.jl`, `realization.jl` |
| Map algebras | `core/algebra/` | `algebras.jl`, `actions.jl` |
| Algebraic tensor products | `core/` | `constructions/tensors.jl`, `algebra/tensor_maps.jl`, `algebra/tensor_units.jl` |
| Shared algebra bindings | `quantum/algebras/` | `algebras.jl`, `display.jl` |
| Canonical algebras | `quantum/formalisms/canonical/algebras/` | `algebras.jl`, `bindings.jl`, `declarations.jl`, `rules.jl`, `actions.jl`, `parser.jl` |
| Automatic simplification | `quantum/formalisms/canonical/simplification/` | `entrypoints.jl`, `rules.jl`, `local.jl`, `basis_actions.jl`, `scalar_contraction.jl`, `joint.jl`, `joint_properties.jl` |
| Canonical notation | `quantum/formalisms/canonical/display/` | `display.jl`, `dirac.jl`, `scalar_factors.jl`, `diagram_adapters.jl`, `sums.jl`, `algebras.jl` |
| State families, resolutions and density operators | `quantum/formalisms/canonical/states/` | `labels.jl`, `delta.jl`, `domains.jl`, `families.jl`, `finite_labels.jl`, `state_families.jl`, `overlap_rules.jl`, `overlaps.jl`, `resolutions.jl`, `density.jl` |
| Representations and traces | `quantum/formalisms/canonical/representations/` | `tables.jl`, `basis_change.jl`, `matrix_labels.jl`, `operator_matrices.jl`, `trace_sum.jl`, `trace.jl`, `partial_trace.jl` |
| Operator functions and Taylor polynomials | `quantum/formalisms/canonical/operator_functions/` | `cos.jl`, `sin.jl`, `exp.jl`, `power.jl`, `actions.jl`, `series.jl` |
| Explicit transformations and sums | `quantum/formalisms/canonical/transformations/` | `checks.jl`, `expansion.jl`, `coefficients.jl`, `rewriting.jl`, `substitution.jl`, `selection.jl`, `set_zero.jl`, `numerical.jl`, `exchanges.jl`, `ordering.jl`, `sums.jl` |
| Mixed states and finite spectral functions | `quantum/formalisms/canonical/states/` | `statistics.jl` |
| Frames and harmonics | `quantum/formalisms/canonical/transformations/` | `frames.jl`, `series.jl`, `harmonics.jl`, `rotating_frames.jl` |
| Perturbation theory | `quantum/formalisms/canonical/transformations/` | `schrieffer_wolff.jl`, `finite_sw.jl`, `transitions.jl`, `driven_sw.jl`, `occupation_sw.jl` |
| Shared rendering | `display/` | `display.jl`, `labels.jl`, `latex_scalars.jl`, `algebras.jl` |
| Map diagrams | `display/` | `diagrams.jl`, `diagram_structure.jl`, `diagram_display.jl`, `diagram_tikz.jl` |
| Structure graphs | `display/` | `structure_diagrams.jl`, `structure_display.jl` |
| Geometry | `core/geometry/` | `fiber_bundles.jl`, `sections.jl`, `vector_bundles.jl` |

Declare shared query functions before adding methods that depend on
concrete types. For example, add membership methods specialized on
`Map` after defining `Map`. Keep the composition property list in
`composition_properties.jl` and introduce the corresponding checks as
their mathematical structures become available.

## How to verify a phase

Mirror the source directories under `test/`. Include each suite from
`test/runtests.jl` as it becomes runnable. Use `test/integration/` for
the calculations that cross layers. Run from the repository root using
the project's Julia 1.10 compatibility and existing dependency constraints.

~~~sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using SymbolicQuantumTheory'
julia --project=. -e 'using Pkg; Pkg.test()'
~~~

At each phase, verify package loading, the listed cases and all earlier
suites. Assert on expressions, spaces, properties and unresolved conditions.
Printed formulas alone cannot distinguish two symbols with the same name.

Add short Julia notebooks to [examples/](../examples/README.md) as each
phase introduces new features. Keep each notebook focused on one idea,
activate the repository project and show a concrete symbolic result.
Link it from the examples index and verify it in a fresh kernel.

## Phase 1 — Spaces, structures and properties

Build the [shared interface](core/interface.md), [structured spaces](core/structures.md)
and [space identity](core/spaces.md). Store immutable defining data.
Select a structure by query before dispatching on it. Reserve operation
map construction for the phases that introduce those operations.

**Acceptance tests** in `test/core/spaces.jl` and `test/core/structures.jl`

- [x] Two bare spaces named $X$ compare equal, hash equally and occupy
  one entry in a Julia `Set`. A space named $Y$ adds a second entry.
- [x] Reorder independent structures and repeat a declaration. Equality
  and hashing remain stable. Changing defining data or a property
  parameter produces a distinct space.
- [x] A child structure supplies its parent. Two distinct matching
  structures require an explicit selection in either tuple order.
- [x] Comparing or hashing a space terminates without constructing its
  operation maps. An absent declaration leaves the claim open.

## Phase 2 — Points, maps and composition

Add [function spaces](core/maps/function_spaces.md), [signatures](core/maps/maps.md)
and [composition](core/maps/composition.md). Distinguish the stored tree
from the ordered factors used for comparison and [property propagation](core/maps/composition_properties.md).
Start with ordinary maps and a shared property such as injectivity.

The Phase 2 API uses `Map(:f, X, Y)` or `Map(:f, Maps(X, Y))`.
Use `Point(X, :x)` for ordinary inputs and a `Map` for a member of
a function space. For `m = h ∘ (g ∘ f)`, inspect `m.arguments` for
the written pair `(h, g ∘ f)` and `factors(m)` for `(h, g, f)`.
For a product domain, an explicit signature can group input factors
into slots. Flattening the slots must recover the domain factors in order.

**Acceptance tests** in `test/core/maps/`

- [x] For $f:X\to Y$ and $g:Y\to Z$, $g\circ f$ has endpoints $X,Z$
  and operands `(g, f)`. Reject mismatched endpoints even for identities.
- [x] Both groupings of $h\circ g\circ f$ retain their written operands
  and expose the same ordered factors and guarantees. Check that inserting
  explicit identities preserves the other map's space, signature and
  declarations. Identity evaluation returns the original argument.
- [x] For $F:X\to\mathrm{Maps}(Y,Z)$, $F(x)$ is a map and $F(x)(y)$
  belongs to $Z$. A map-valued argument triggers evaluation. Never
  reinterpret a failed evaluation as composition.
- [x] Same-name points with different declarations remain distinct.
  Same-name primitive maps must also agree on their distinguished space
  and full signature. Additional membership leaves `.space` unchanged.

## Phase 3 — Relations, domain checks and scalar integration

Implement immutable [relations](core/relations.md), recursive
[domain checks](core/domains.md) and a single directed rewrite at a time.
Use the [symbolic integration plan](core/symbolic_integration.md) to test
TermInterface with the project's pinned Symbolics and SymbolicUtils versions.
Check premises before simplifying scalars or rebuilding a matched term.

The [local equations example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/local_relations.ipynb) shows
how `substitute(expr, from, to, R)` uses an equation in scope and returns
the result with extended relations. `rewrite_once(expr, rule, R)` accepts
a selected directed rule, checks its premises and leaves the scope intact.
The [SymbolicUtils example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/symbolic_rules.ipynb) shows how to
guard a pattern with a mathematical premise.

Use `domain_conditions(expr, R)` to inspect unresolved conditions.
Contradicted requirements raise an error. The [guarded operations example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/guarded_operations.ipynb)
uses `guarded_divide(a, a)` to retain the denominator until a nonzero
assumption justifies cancellation. A native quotient simplified before
entering the core no longer carries this information.

**Acceptance tests** in `test/core/relations.jl`, `test/core/domains.jl`
and `test/core/symbolic/`

- [x] With $g\circ f=I_X$ supplied locally, reduce $g\circ(f\circ a)$
  to $a$. Leave $f\circ g$ alone. Repeat without the equation and
  verify that the first reduction is unavailable.
- [x] Union of two collections is order-independent and removes
  duplicates. Opposite rules coexist. An explicitly selected direction
  produces the same single step under either union order.
- [x] Substituting an equal symbol returns the expression and extended
  relations. Transfer injectivity locally. Neither the original symbol
  nor the original relations acquire the fact.
- [x] Reject a zero denominator. For unknown $a$, retain $a/a$ with
  $a\ne0$ visible. Reduce to $1$ only with sufficient evidence. Exercise
  the core division operation before native simplification can erase $a$.
- [x] Traverse and rebuild a composite through the symbolic bridge.
  Preserve operand order and reject a repeated-variable match between
  same-name maps with distinct declarations.

## Phase 4 — Products and pullbacks

Add [Cartesian products](core/constructions/products.md) and
[pullbacks](core/constructions/pullbacks.md). Reuse phase 3 to guard the
compatibility equation for a pullback pairing.

The [Cartesian product example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/cartesian_products.ipynb)
shows how grouped inputs and block projections work. The
[pullback example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/pullbacks.ipynb) uses `domain_conditions`
to inspect pending compatibility. Call `simplify_projection` with the
local relations to reduce a projection once its conditions hold.
Constructing a composition preserves the written map tree.

**Acceptance tests** in `test/core/constructions/`

- [x] Both groupings of $X\times Y\times Z$ give the same ordered
  factors. The projections on $X\times X$ select distinct positions.
- [x] All four calls `h(x,y,z)`, `h((x,y),z)`, `h(x,(y,z))` and
  `h((x,y,z))` have the same operands. The default signature has one
  unmarked slot. An explicit $(X\times Y,Z)$ signature keeps two slots.
- [x] For $f:X\times Y\to A$ and $g:Z\to B$, the product map applied
  to $(x,(y,z))$ yields $(f(x,y),g(z))$. Check the block projections.
- [x] Pullbacks defined by $x=y$ and $x^2=y$ differ on $(2,4)$.
  For symbolic $a,b$, retain the requirement $f\circ a=g\circ b$ until
  established. Only then simplify both projections of the pairing.

## Phase 5 — Algebra and linear maps

Implement [algebraic structures](core/algebra/structures.md), [vector
spaces](core/algebra/vector_spaces.md) and [linear map spaces](core/algebra/hom.md).
Construct operation maps on demand. Use the shared structure queries for
both the function space and vector space aspects of a Hom space.

The [vector spaces notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/vector_spaces.ipynb) shows
how to compose a linear map with addition and check which coefficients
can pass through a real-linear map. The [linear map spaces
notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/linear_map_spaces.ipynb) evaluates an operator
family and uses `collect_coefficients` to combine terms with the same
ordered factors. A local equation in `Relations` can establish equality
between differently ordered products for one calculation.

**Acceptance tests** in `test/core/algebra/`

- [x] Repeated requests for addition on $V$ give structurally equal maps
  $V\times V\to V$. A linear $T:V\to W$ composes with this addition
  and distributes over it.
- [x] Compatible linear maps compose into the Hom space over the common
  field. A member also belongs to the ordinary map space and retains its
  Hom space when evaluated through the larger space's identity.
- [x] For real-linear complex conjugation $C$, permit real scalars to
  pass through. Do not extract $i$ unchanged from $C(iv)$.
- [x] Verify $(S+T)(v)=S(v)+T(v)$. Collect $aAB+bAB$ as $(a+b)AB$
  while leaving $aAB+bBA$ uncollected without a commutation relation.
- [x] For a map $A$ into an endomorphism space, $A(t)$ is linear and
  $A(t)(v)$ is a vector. The outer map need not be linear in $t$.

## Phase 6 — Hilbert spaces, boundedness and adjoints

Build [inner products](core/algebra/inner_products.md), [completeness](core/algebra/hilbert_spaces.md),
[bounded maps](core/algebra/bounded_maps.md), [duals and adjoints](core/algebra/duals_and_adjoints.md)
and [operator properties](core/algebra/operator_properties.md) in that order.
This is where the earlier rules for signatures, composition and local
substitution meet.

The Phase 6 examples cover [inner product slots and completeness](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/inner_products.ipynb),
[bounds and Riesz expansion](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bounded_maps_and_adjoints.ipynb),
[operator identities](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_identities.ipynb) and
[restricted adjoint domains](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/restricted_adjoints.ipynb).

**Acceptance tests** in `test/core/algebra/` and `test/integration/operators.jl`

- [x] Check $b(iv,w)=-i b(v,w)$ and $b(v,iw)=i b(v,w)$, including a
  product vector space where each slot spans multiple factors.
  Finite dimension over $\mathbb R$ or $\mathbb C$ suffices for
  completeness. An unrelated complete metric alone does not.
- [x] For bounded $f:H\to\mathbb C$ and linear $g:\mathbb C\to H$,
  $h:H\to H$ on infinite-dimensional $H$, both groupings of $hgf$
  establish boundedness via $hg$. Leave boundedness of $h$ open.
  For two known bounds $M,N$, verify the composite bound $MN$.
- [x] Keep $A^\dagger$ symbolic with reversed endpoints. Explicit Riesz
  expansion gives the same action. Verify $(iA)^\dagger=-iA^\dagger$,
  $(BA)^\dagger=A^\dagger B^\dagger$ and the double adjoint for bounded
  maps with matching pairings. Changing a pairing changes the expression.
- [x] For a densely defined operator, retain the adjoint's own domain.
  Do not apply full-space product or double-adjoint rules on the strength
  of density alone. Keep unresolved vector membership visible.
- [x] Each of `Unitary()` and `OrthogonalProjection()` gives the same
  symbol and hash as its explicit components. Verify both cancellations
  for a unitary. For the unilateral shift $S$, reduce $S^\dagger S$
  and leave $SS^\dagger$ intact.
- [x] With unitary $A,B,D$ and local $AB=C$, rewrite $D(AB)$ to $DC$.
  The extended relations establish unitarity of $DC$ through $C$.
  Repeat with a local Hermiticity assumption on $D(AB)$ and check that
  it transfers to $DC$. Neither fact becomes a declaration on $C$.

## Phase 7 — Canonical quantum mechanics

Build [flat quantum expressions](quantum/formalisms.md) and the
[measurement walkthrough](quantum/hilbert_space_roadmap.md#first-calculation).
Interpret the complete chain using the operand roles. Keep the core
responsible for mathematical validity.

**Acceptance tests** in `test/quantum/canonical/` and
`test/integration/measurement.jl`

- [x] Atomic and composite expressions share `QExpr{CanonicalQuantumMechanics}`.
  Flatten nested sums and products separately, preserving order.
  Both groupings of $\psi\phi^\dagger\chi$ yield the same ket.
- [x] With $H=\mathbb C$, distinguish the scalar overlap from the
  outer-product operator even when all map endpoints coincide.
- [x] For kets, `Normalized()` expands to `Isometry()`. Check that
  $U\psi$ stays normalized and that $\psi\psi^\dagger$ for the first
  basis vector of $\mathbb C^2$ sends the second to zero.
- [x] An everywhere-defined linear operator can act on a ket without a
  boundedness declaration. Assign the bra role to a composed functional
  only with continuity evidence. A restricted operator still requires
  an admissible input.
- [x] Construct the five factors below and check every intermediate
  endpoint. Evaluate the complete map at $1$ to obtain the scalar.

$$
\mathbb C \xrightarrow{\psi} H \xrightarrow{U} H
\xrightarrow{P} H \xrightarrow{U^\dagger} H
\xrightarrow{\psi^\dagger} \mathbb C
$$

- [x] Derive the opening norm formula using $P^\dagger P=P$. Verify
  $p(I)=1$, $p(0)=0$, $p(I-P)=1-p$, $0\le p\le1$ and invariance
  under a global phase. Keep the projected ket's original norm.
- [x] Reject the same rewrite for $I/2$. Its expectation is $1/2$
  while the squared norm is $1/4$.

The [Phase 7 notebooks](../examples/README.md#phase-7) show the role
checks, the symbolic calculation and a two-dimensional example with
exact rational amplitudes.

## Map algebras

Use [local composition and point rules](core/algebra/map_algebras.md)
across ordinary spaces, including maps between a base and total space.
The [example notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_actions.ipynb) also applies
the same interface to spin raising maps.

**Acceptance tests** in `test/core/algebra/composition_rules.jl`

- [x] Support compositions across several spaces and point actions in
  one local scope. Check a bundle map covering a base map.
- [x] Instantiate [parameterized rules](core/algebra/map_algebras.md#rules-with-parameters)
  on demand for map products and point actions. Check the resulting
  expressions against the same spaces and domain conditions.
- [x] Rebuild a rule block with new maps, points and spaces. Keep
  omitted inputs and the original algebra unchanged.
- [x] Reduce $\pi\circ s$ to $\mathrm{id}_B$ and show $s\circ\pi$
  is idempotent using only the declared section law.
- [x] Keep unresolved membership visible and check conditional rules,
  incompatible endpoints, cycles and rewrite limits.
- [x] Apply two raising steps in separate spin spaces with exact coefficients.

## Quantum algebras

Wrap a core `Algebra` with [local quantum rules](quantum/algebras_and_families.md#quantum-rules-on-a-fixed-system).
Use the [spin-½ notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/spin_half.ipynb) to compare the
operator calculation with the underlying action on vectors. The
[angular momentum notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/angular_momentum.ipynb)
keeps $j$ and $m$ as the two arguments of one state family, with
$m$ ranging from $-j$ to $j$ in unit steps.
The [oscillator](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/harmonic_oscillator.ipynb) and
[charge shift](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_shift.ipynb) show how the set of
allowed labels affects the action of an adjoint.

**Acceptance tests** in `test/quantum/canonical/` cover `algebras.jl`,
`namespaces.jl`, `reusable_algebras.jl`, `display.jl`, `angular_momentum.jl`
and `charge_oscillator.jl`.

- [x] Use `@algebra` with maps or with quantum expressions. Keep
  `QAlgebra{F}` rules and their core counterparts local to the calculation.
- [x] Support a formalism in the header or as a single `@formalism`
  section. Verify [parser dispatch](../test/quantum/canonical/formalism_selection.jl),
  captured inputs, reusable declarations and the canonical default.
- [x] Bind only the declared algebra name. Access operators, families
  and derived expressions through that algebra or destructure them
  explicitly. Check that declarations with repeated member names coexist.
- [x] Use one charge declaration for two independent transmons and
  realize the same declaration on an existing Hilbert space. Verify
  local scalar overrides and independent core rules.
- [x] Check products, commutators, ket actions and scalar overlaps, including
  both groupings of $J_+J_-|\uparrow\rangle$.
- [x] Distinguish zero kets from scalar zeros. Preserve system and role
  checks when the Hilbert space is the scalar field.
- [x] Render named kets, bras, overlaps and outer products in Dirac notation.
- [x] Preserve both labels in `ket((j, m), H)` and render the ket, its
  adjoint and overlaps in Dirac notation.
- [x] Declare operators and a basis with dependent labels. Use
  `simplify(expr)` to apply the bound algebra. Verify that the
  corresponding rules act on vectors in the core.
- [x] Use one set of operators for multiple values of $j$. Check both
  ladder products independently at the endpoints and in the interior,
  then use their difference and sum to verify the commutator and $J^2$.
- [x] Use a formal adjoint pair on the nonnegative integers. Check the
  oscillator commutator from the two ordered products at the vacuum and
  on excited states.
- [x] Infer the inverse action of a declared unitary integer translation.
  Verify both unitary identities, a symbolic charge commutator and the
  exact matrix element of a derived operator.

## Tensor products and local actions

Follow the [core tensor plan](core/constructions/tensor_products.md).
Start with vector spaces and existing map algebras. The first three
steps must demonstrate the joint calculation with the current quantum
interface. Keep each step independently testable.

- [x] **Positional and indexed tensor spaces and vectors** in `test/core/constructions/`.
  Check fields, dimension, both groupings of three factors, repeated
  positions, multilinearity, typed zero and a general unfactored point.
- [x] **Maps and embedding** in `test/core/constructions/tensor_products.jl`. Check rectangular
  maps, interchange, identities, ambiguous placement and a joint map
  that cannot be split. Retain errors for noncomposable ordinary maps.
  The [tensor notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/tensor_actions.ipynb) shows two local actions.
- [x] **Local rules** in `test/integration/tensor_actions.jl`.
  Check independent parameterized actions and guarded rewrites. Use
  `generate_map`, `ket_vector` and the two existing `.core` values
  to obtain $6|2,3\rangle$ for the charge coupling. Verify the two
  shift directions and the action on a superposition. Run this before
  making any changes under `src/quantum/`.
- [x] **Symbolic endpoints** in `test/quantum/canonical/`. Track inputs
  and outputs by system without constructing lifted maps. Reject
  products such as `q1.N * q2.charge(3)` when a ket or bra omits an
  operator's system. Keep local rule order and reject
  incompatible same-system products. This step can precede completion.
- [x] **Addition** in `test/quantum/canonical/`. Check the [sum rules](core/constructions/tensor_products.md#addition)
  for local operators and kets. Preserve repeated terms. Accept joint
  kets constructed in opposite factor orders and reject a sum of kets
  on different systems.
- [x] **Wrapper comparison** in `test/quantum/canonical/joint_expressions.jl`. Match each
  short expression against the core result, including a second action
  on a simplified ket. Preserve ordinary overlaps and outer products.
  Check the disjoint commutator and verify $N_1+10N_2$ gives 32 on
  the same labelled state in both construction orders.
  Add `examples/two_transmons.ipynb` with a charge coupling and a local
  shift. Link the new notebook from the example index, execute both in
  fresh kernels and run the full regression suite.

## Joint map generation

The [map generation notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/generate_map.ipynb) compares
the quantum calculation with the action of a generated core map.
See the [endpoint convention](core/constructions/tensor_products.md#7-generating-one-map).

- [x] **Tensor unit** in `test/core/algebra/tensor_units.jl`. Check that
  an input scalar is applied once, that scalar outputs multiply, and
  that a physical copy of the scalar field remains a labelled factor.
- [x] **Joint maps** in `test/integration/joint_map_generation.jl`.
  Check products, sums, kets, local actions, bras and scalar paths.
  Compare the maps with independently built tensors and verify the
  action on concrete vectors and against the charge algebra rules.
  Preserve declared adjoints and the domain conditions of restricted maps.

## Joint quantum measurements

Follow the [joint calculation](quantum/hilbert_space_roadmap.md#joint-quantum-measurements).
Keep the public helpers short. They form ordinary `QExpr` products and
call `simplify` with the caller's relations. Put reusable reductions
in the simplifier and proof rules in the property queries. Use the
same helpers for one system and many.

- [x] **Squared norms** in `test/quantum/canonical/joint_expressions.jl`.
  Start with `squared_norm(ψ) == simplify(ψ' * ψ) == 2` for the
  two-transmon sum. Check complex coefficients, nonzero cross terms,
  reversed system order and an unresolved local overlap. Reject
  incomplete operator actions at multiplication.
- [x] **Expectations** in `test/integration/joint_measurement.jl`.
  Compare `expectation(ψ, A)` and `expectation(ψ, U, A)` with their
  explicit products.
  Check a local action, a coupled action and a nontrivial evolution.
  Reject an unrelated system and retain the input scale.
- [x] **Properties** in `test/quantum/canonical/joint_properties.jl`. Derive only the
  evidence needed for measurement from local facts, ordinary products
  and scoped relations. Check independent unitaries, a local projection
  and its complement. Keep assumptions local. A sum of unitaries,
  an unknown domain or an undeclared bound supplies no automatic proof.
- [x] **Measurement** in `test/integration/joint_measurement.jl`.
  Check the [Bell state](quantum/hilbert_space_roadmap.md#bell-state-acceptance-example),
  global phase invariance and agreement of each outcome with its
  projected squared norm. Reject an unnormalized state, unverified
  evolution and `I/2` as a projection. Preserve the projected ket's scale.
- [x] **Regression and example.** The symbolic calls work without
  generating a joint map. The single-system results in
  `test/integration/measurement.jl` still pass. The [Bell state
  example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/joint_measurement.ipynb) ran in a fresh Julia
  kernel. The full suite includes a rewrite budget check for repeated
  local actions.
- [x] **Scalar performance.** Run the [Bell state benchmark](../benchmark/joint_measurement.jl)
  after warm-up. Check the same products with changed algebra coefficients
  and scoped overlap equations to detect reuse across calculations.

## Algebra-driven simplification

The [simplification plan](quantum/algebra_simplification.md) starts with
the same declared operator acting on a ket, inside an overlap and on
one factor of a joint state.

- [x] Prepare basis rules per algebra instance and share their application
  between local ket actions and scalar contraction.
- [x] Reuse validated replacements for ordered products and commutators.
  Retain the checks that depend on operands and scoped relations.
- [x] Share the local reducer across independent systems and scalar paths.
  Compare the results and allocations with the recorded baseline.

The [QExpr update](quantum/joint_action_simplification.md#delivery-order)
extends this work to sums of formal ladder operators.

- [x] 1. Reproduce the order-dependent Fock action and premature adjoint check.
- [x] 2. Reduce complete joint products before composite domain inference.
- [x] 3. Verify guards, superposition cross terms, all 18 demo cases and budgets.
- [x] 4. Separate public entry points and local basis actions from the rule loop.
- [x] 5. Consolidate product rebuilding and ordered term matching.
- [x] 6. Measure grouping allocations and verify the trace and measurement paths.

## Exact coefficients and numerical evaluation

See the [exact coefficient guide](core/exact_scalars.md) for examples
and benchmark results.

- [x] Reduce exact weights on local and joint states, scalar results
  and explicitly collected operator words. Check both a single weight
  and two weights that combine to one.
- [x] Share exact scalar construction in core. Keep function calls on
  operators in the canonical formalism.
- [x] Add `numerical` for scalars and canonical expressions. Preserve
  state labels, free parameters and unresolved domain conditions.
- [x] Compare the warmed benchmarks, run the regression suite and verify
  the exact and numerical notebook examples in a fresh kernel.

## Core Hilbert tensor products

The [formal construction](core/constructions/tensor_products.md#4-inner-products-and-completion)
is an independent follow-up for explicit spaces and maps.

- [ ] In `test/core/algebra/` verify the induced pairing, compatibility
  with the scalar unit maps, completion, adjoints and a bounded unitary
  example. Keep undeclared bounds and domain conditions unresolved.

## Map diagrams

The [display conventions](00_overview.md#diagrams-in-the-notes-documentation-and-package)
apply to maps and to the paths behind quantum expressions. The
[diagram notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/map_diagrams.ipynb) shows the LaTeX
output and saves a plain-text fallback.

- [x] In `test/core/maps/diagrams.jl`, check application order, repeated
  spaces, explicit identity arrows and successive point images.
- [x] Distinguish open comparisons, supplied equalities, contradictions
  and the intrinsic equality of a pullback square. Verify that inspecting
  a relation in one scope leaves the next comparison unchanged.
- [x] Check the notebook display of maps and the factor labels in a
  generated quantum map. Preserve the ordinary Dirac display of a ket.
- [x] Distinguish a named Hilbert space from its vector space and the
  underlying set. Expand the structure to a requested depth and show
  established properties in the active scope.
- [x] Generate linearity squares from addition and scalar multiplication.
  Verify the two paths, the scalar field and the source of the linearity
  guarantee.
- [x] Export TikZ-cd source, render SVG with a local TeX installation and
  keep default LaTeX display independent of external executables. See the
  [charge structure notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/diagram_structure.ipynb).

### Structure graphs

The [notebook layout plan](core/maps/diagram_layout.md) separates ordinary
map signatures, `diagram(map)` for paths and `structure_diagram(object)`
for the structure of a map, space or point. The optional IJulia extension
registers the Mermaid output format. The text outline uses the same
nodes and relationships.

- [x] Check the compact signature of a composite against the path showing
  its intermediate space. Preserve point traces, law squares and TikZ export.
- [x] Verify shared spaces in a pullback, labelled systems in a tensor
  product and the carrier of a point. Check scoped properties, pending
  requirements, depth limits and safe Mermaid labels.
- [x] Execute the [structure](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/diagram_structure.ipynb) and
  [shared spaces](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/structure_graphs.ipynb) examples. Inspect
  saved outputs in JupyterLab and verify the outline in an HTML export.

## Geometry branch

After phase 4, implement [fiber bundles](core/geometry/fiber_bundles.md)
and [sections](core/geometry/sections.md). Add [vector bundles](core/geometry/vector_bundles.md)
once phase 5 supplies linear structure. This branch can progress
independently of phases 6 and 7.

**Acceptance tests** in `test/core/geometry/`

- [ ] For a section $s$ of $\pi$, simplify $\pi\circ s\circ f=f$.
  Show $s\circ\pi$ is idempotent and leave it distinct from the identity
  in a trivial bundle with a nontrivial fiber.
- [ ] Check the Möbius seam condition $q(1)=-q(0)$. Accept the zero
  section and reject a nonzero constant choice.
- [ ] Form $s+t$ through $E\times_M E$ and retain its section space.
  Reject fiberwise addition over provably different base points.

## After the first calculation

Use the [quantum roadmap](quantum/roadmap.md) for the sequence and
acceptance checks. See the [constructor and identity migration](quantum/state_families.md).

- [x] A1–A2. Separate general kets from declared basis kets and allow
  [multiple bases](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiple_bases.ipynb) on the same system.
- [x] A3. Add general and [spectral families](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/eigenfamilies.ipynb) with independent evidence.
- [x] B1. Supply finite [overlaps and coordinate changes](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/basis_change.ipynb).
- [x] B2–B3. Compute operator matrices on complete finite bases and explicit label selections.
- [x] C1. Support [ordered algebra](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/ordered_algebra.ipynb), scoped substitutions and directed single-step rewrites.
- [x] C2. Order generators with [exchange corrections and optional derivations](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_ordering.ipynb).
- [x] C3. Add indexed sums and [identity resolutions](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/identity_resolution.ipynb).
- [x] Review the [source organization](source_inventory.md#organization-review) after C3 and identify shared helpers.
- [x] Separate shared `QExpr{F}` from canonical metadata and verify
  [loading without canonical mechanics](../test/quantum/expressions/shared.jl).
- [x] Separate shared `QAlgebra{F}` from canonical rule compilation and
  [verify a second formalism](../test/quantum/algebras/shared.jl).
- [x] Group family domains and finite representations. Verify
  [partial selections](../test/quantum/canonical/basis_change.jl) across all four operations.
- [x] Keep [expansion](../test/quantum/canonical/transformations.jl) explicit.
  Apply [operator ordering](../test/quantum/canonical/ordering.jl) on request
  or when an algebra declares a default with `@order`.
- [x] Separate shared map rendering and canonical notation in the
  [final stage](source_inventory.md#completed-stages). Verify that
  [core diagrams](../test/core/maps/shared_display.jl) render without quantum sources.
- [x] D1. Add [finite traces and density operators](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/finite_trace.ipynb).
- [x] D1 revision. Add [`@trace` and basis-independent trace and density checks](quantum/traces.md).
- [x] Hold symbolic [sums with free indices and Kronecker deltas](quantum/traces.md#symbolic-sums-and-free-indices) until explicit expansion.
- [x] D2. Implement [`ptrace` for subsystem reductions](quantum/traces.md#subsystem-reduction).
- [x] Share [basis contractions](quantum/traces.md#contraction-using-basis-actions-and-overlaps)
  across expectations, traces and partial traces. Measure the
  [Bell reduction](../benchmark/bell_reduction.jl) after warmup.
- [x] Support [formal core traces](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/core_trace.ipynb) and
  independent `tr` and `ptrace` methods for each quantum formalism.
- [x] D3. Compare [purity and von Neumann entropy](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/mixed_state_statistics.ipynb).
- [ ] D4. Add generalized measurements and channels.
- [x] E. Check [changes of frame](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/hamiltonian_frames.ipynb) and
  [static second-order block transformations](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/dispersive_pair.ipynb).
- [x] E. [Share the Hamiltonian transformation and solve for SW generators](quantum/algebraic_schrieffer_wolff.md)
  using symbolic transition rules. Verify the finite and algebraic paths
  against the same examples.
- [x] E. Differentiate the scalar coefficients of supplied generators
  and check the noncommuting connection through degree three.
- [x] E. Solve for harmonic SW generators and static single-mode
  occupation-dependent gaps. Separate exact rotation and RWA.
- [ ] E. Derive evolution for time-dependent Hamiltonians.
- [ ] F. Build occupation models, particle sectors and Wick expansions.
- [ ] G. Develop the core constructions alongside their first consumers.
  The [geometry branch](#geometry-branch) can proceed independently.

Mixed-formalism operations and general proof search remain open.

[Overview](00_overview.md) · [Handoff](HANDOFF.md) · [Consistency review](consistency_review.md)
