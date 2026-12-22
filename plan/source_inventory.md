# Source inventory and reorganization notes

All five stages of the [reorganization](#organization-review) are complete.
Core maps and diagrams load without the quantum layer. Shared quantum
expressions and algebra bindings load without canonical mechanics.
Canonical mechanics supplies its own notation and diagram methods.

## Where to start

[SymbolicQuantumTheory.jl](../src/SymbolicQuantumTheory.jl) defines one
module and the include order. Directories group related methods in that
module. The [IJulia extension](../ext/SymbolicQuantumTheoryIJuliaExt.jl)
registers the Mermaid MIME type. It lives outside `src`.

| Location | Files | Responsibility |
| --- | ---: | --- |
| `src/` | 1 | Module entry point, exports and default formalism selection |
| `src/core/` | 10 | Core entry point, spaces, points, structures, properties, membership, domains and relations |
| `src/core/maps/` | 6 | Functions, signatures, evaluation and composition |
| `src/core/symbolic/` | 6 | Exact scalar construction, power simplification, numerical evaluation, TermInterface and rule adapters |
| `src/core/constructions/` | 4 | Cartesian products, lattices, pullbacks and tensor spaces |
| `src/core/algebra/` | 15 | Linear structures, map algebras, analytic properties, tensor maps, formal traces and finite basis evaluation |
| `src/display/` | 10 | Shared labels, scalar typesetting, algebra summaries, map signatures, paths, structure graphs and rendering backends |
| `src/quantum/` | 1 | Shared formalism interface |
| `src/quantum/algebras/` | 2 | Shared `QAlgebra{F}` bindings, member access, reuse, formalism checks and display |
| `src/quantum/expressions/` | 1 | Shared `QExpr{F}` construction, arithmetic, comparison and plain text |
| `src/quantum/algorithms/` | 5 | Shared commutator closure, verified recurrences, result display and exact exponential action |
| `src/quantum/formalisms/canonical/` | 10 | Canonical entry point, atoms, expression metadata, roles, paths, local scalar and domain checks, interpretation, realization and measurements |
| `src/quantum/formalisms/canonical/algebras/` | 9 | Canonical parser, constructors, operator families, joint bindings, identities, rule preparation and action lowering |
| `src/quantum/formalisms/canonical/many_body/` | 4 | Boson and fermion modes, sparse occupations, indexed relations and symbolic site sums |
| `src/quantum/formalisms/canonical/states/` | 11 | Label identity, Kronecker deltas, domains, state families, finite selections, overlap rules, resolutions, density operators and statistics |
| `src/quantum/formalisms/canonical/representations/` | 7 | Table construction, coordinate changes, matrix label order, operator matrices, symbolic diagonal sums, traces and subsystem reductions |
| `src/quantum/formalisms/canonical/simplification/` | 7 | Public entry points, rule matching, basis actions, local and joint reduction, scalar contraction and joint properties |
| `src/quantum/formalisms/canonical/operator_functions/` | 6 | Operator powers, formal sine, cosine and exponential, eigenstate actions and Taylor polynomials |
| `src/quantum/formalisms/canonical/transformations/` | 21 | Transformation checks, expansion, term selection and removal, coefficient collection and numerical evaluation, factoring, direct substitution, rewriting, ordering, bound sums, commutator closure, frames, harmonics, rotating-wave approximation and Schrieffer–Wolff calculations |
| `src/quantum/formalisms/canonical/display/` | 6 | Dirac notation, scalar factors, algebra summaries, diagram adapters and bound sum rendering |

Counts exclude subdirectories. Of 142 source files, eight load directly from
the module entry point. [Core](../src/core/core.jl) loads 40 files,
[shared display](../src/display/display.jl) loads nine,
[shared algorithms](../src/quantum/algorithms/algorithms.jl) loads four and
[canonical mechanics](../src/quantum/formalisms/canonical/canonical.jl)
loads 67. The canonical [algebra](../src/quantum/formalisms/canonical/algebras/algebras.jl)
entry point loads eight more files and [display](../src/quantum/formalisms/canonical/display/display.jl)
loads five.

[Core algebra summaries](../src/display/algebras.jl) provide the shared
layout. [Quantum summaries](../src/quantum/algebras/display.jl) show the
formalism and member groups. [Canonical mechanics](../src/quantum/formalisms/canonical/display/algebras.jl)
adds operator properties, family signatures and rule previews.

## Public API by task

Each of the 200 exported names appears once below, including constructors,
properties, constants and macros. Shared functions have methods in
several files. The links identify useful starting points.

| Task | Public names |
| --- | --- |
| [Describe spaces](../src/core/spaces.jl) and [structures](../src/core/structures.jl) | `AbstractSpace`, `Space`, `AbstractStructure`, `NoStructure`, `Property`, `hasstructure`, `structure`, `hasprop`, `belongs`, `satisfies`, `Point` |
| [Define and compose maps](../src/core/maps/maps.jl) | `AbstractFunctionSpace`, `MapSpace`, `Maps`, `Signature`, `AbstractMap`, `Map`, `domain`, `codomain`, `identitymap`, `factors`, `evaluate`, `Injective`, `Membership` |
| [Scope assumptions](../src/core/relations.jl) and [rewrite](../src/core/rewriting.jl) | `Assumption`, `Equation`, `RewriteRule`, `Relations`, `extend`, `rewrite_once`, `substitute` |
| [Check domains](../src/core/domains.jl) | `ConditionStatus`, `Established`, `Contradicted`, `Unresolved`, `Not`, `condition_status`, `domain_requirements`, `domain_conditions` |
| [Use symbolic scalars](../src/core/symbolic/scalars.jl) | `guarded_divide`, `ScalarQuotient`, `Nonzero`, `symbolic_rewrite_once` |
| Approximate [closed scalar values](../src/core/symbolic/numerical.jl) or [quantum coefficients](../src/quantum/formalisms/canonical/transformations/numerical.jl) | `numerical` |
| [Build Cartesian products](../src/core/constructions/products.jl) | `×`, `ProductSpace`, `productspace`, `productpoint`, `projection`, `pairing`, `simplify_projection` |
| [Describe a lattice](../src/core/constructions/lattices.jl) | `Lattice`, `sites`, `bonds` |
| [Construct pullbacks](../src/core/constructions/pullbacks.jl) | `pullback`, `pullback_pair`, `pullback_point`, `concrete_map`, `concrete_point`, `EqualTo` |
| [Build tensor spaces](../src/core/constructions/tensors.jl) and [maps](../src/core/algebra/tensor_maps.jl) | `tensor`, `⊗`, `indexed_tensor`, `tensor_factors`, `tensor_map`, `tensor_unit_map`, `embed`, `tensor_rules` |
| [Declare algebraic structures](../src/core/algebra/structures.jl) and [linear maps](../src/core/algebra/hom.jl) | `GroupStructure`, `VectorSpaceStructure`, `FieldStructure`, `AlgebraStructure`, `HomSpace`, `RealField`, `ComplexField`, `VectorSpace`, `scalar_field`, `Linear`, `islinear`, `Hom`, `End`, `AbelianGroup` |
| [Compute with linear expressions](../src/core/algebra/operations.jl) | `addition`, `scalar_multiplication`, `multiplication`, `additive_inverse`, `collect_coefficients` |
| [Declare algebras](../src/core/algebra/algebras.jl) and [apply rules](../src/core/algebra/actions.jl) | `Algebra`, `ParametricRule`, `@algebra`, `simplify`, `action` |
| [Select inner products](../src/core/algebra/inner_products.jl) and [Hilbert structure](../src/core/algebra/hilbert_spaces.jl) | `InnerProductStructure`, `InnerProductSpace`, `inner_product`, `induced_norm`, `induced_metric`, `Nonnegative`, `Hilbert`, `FiniteDimensional`, `Complete` |
| [Check boundedness](../src/core/algebra/bounded_maps.jl) and [operator properties](../src/core/algebra/operator_properties.jl) | `Bounded`, `BoundedHom`, `BoundedHomSpace`, `isbounded`, `bound`, `Isometry`, `Coisometry`, `SelfAdjoint`, `Idempotent`, `Unitary`, `OrthogonalProjection`, `Positive` |
| [Duals](../src/core/algebra/duals.jl) and [adjoints](../src/core/algebra/adjoints.jl) | `algebraic_dual`, `continuous_dual`, `riesz`, `inverse_riesz`, `precomposition`, `DenseIn`, `dense_domain`, `expand_adjoint`, `simplify_operator` |
| [Build quantum expressions](../src/quantum/expressions/qexpr.jl) and [bind algebras](../src/quantum/algebras/algebras.jl) | `QuantumFormalism`, `CanonicalQuantumMechanics`, `QExpr`, `QAlgebra`, `HilbertSpace`, `observable` |
| [Construct states and operators](../src/quantum/formalisms/canonical/spaces.jl) | `Kets`, `Bras`, `Operators`, `ket`, `bra`, `operator`, `basis_vector`, `Normalized` |
| [Specify label domains](../src/quantum/formalisms/canonical/states/domains.jl) and [state families](../src/quantum/formalisms/canonical/states/state_families.jl) | `HalfIntegers`, `ℤ`, `ℕ₀`, `ℂ`, `StateFamily`, `EigenFamily`, `eigenket`, `with_family` |
| [Declare operator families](../src/quantum/formalisms/canonical/algebras/operator_families.jl) and [match their rules](../src/quantum/formalisms/canonical/algebras/parameterized_rules.jl) | `@operator D(α) :unitary`, `@action`, `@products`, `@adjoints`, `@identity` inside `@algebra` |
| [Interpret paths](../src/quantum/formalisms/canonical/products.jl) and [generate joint maps](../src/quantum/formalisms/canonical/realization.jl) | `interpret`, `generate_map`, `quantum_role`, `ket_vector` |
| [Form commutators and anticommutators](../src/quantum/algebras/algebras.jl) | `commutator`, `anticommutator` |
| [Inspect the operators generated by repeated commutation](../src/quantum/algorithms/commutator_closure.jl) | `commutator_closure`, `CommutatorClosureResult` |
| [Expand an operator cosine, sine or exponential about zero](../src/quantum/formalisms/canonical/operator_functions/series.jl) | `power_series` |
| [Select subexpressions and summands](../src/quantum/formalisms/canonical/transformations/selection.jl) and [keep or remove matches](../src/quantum/formalisms/canonical/transformations/set_zero.jl) | `find`, `@...`, `terms`, `coefficient`, `set_zero`, `keep_only` |
| [Expand products](../src/quantum/formalisms/canonical/transformations/expansion.jl), [factor sums](../src/quantum/formalisms/canonical/transformations/coefficients.jl) and [order operators](../src/quantum/formalisms/canonical/transformations/ordering.jl) | `expand`, `factor_left`, `factor_right`, `order_operators` |
| [Inspect symbolic indices](../src/quantum/formalisms/canonical/transformations/sums.jl), [contract deltas](../src/quantum/formalisms/canonical/states/delta.jl) and [resolve a basis](../src/quantum/formalisms/canonical/states/resolutions.jl) | `free_indices`, `IndexMembership`, `delta`, `rename_index`, `resolution` |
| [Declare indexed modes](../src/quantum/formalisms/canonical/many_body/modes.jl) and [sum over their sites](../src/quantum/formalisms/canonical/many_body/sums.jl) | `FermionModes`, `BosonModes` |
| [Relate bases](../src/quantum/formalisms/canonical/states/overlaps.jl), [change coordinates](../src/quantum/formalisms/canonical/representations/basis_change.jl) and [compute matrices](../src/quantum/formalisms/canonical/representations/operator_matrices.jl) | `with_overlaps`, `basis_change`, `change_basis`, `overlap_matrix`, `operator_matrix` |
| [Compute pure-state measurements](../src/quantum/formalisms/canonical/measurements.jl) | `measurement`, `expectation`, `squared_norm`, `unit_phase`, `UnitModulus`, `AtMost` |
| [Trace a map](../src/core/algebra/trace.jl) or [quantum operator](../src/quantum/formalisms/canonical/representations/trace.jl), [form a diagonal sum](../src/quantum/formalisms/canonical/representations/trace_sum.jl) and [check density operators](../src/quantum/formalisms/canonical/states/density.jl) | `Spec`, `tr`, `density`, `density_conditions` |
| Trace out [indexed tensor keys](../src/core/algebra/trace.jl) or [quantum systems](../src/quantum/formalisms/canonical/representations/partial_trace.jl) | `ptrace` |
| [Compute mixed-state statistics and finite functions of Hermitian operators](../src/quantum/formalisms/canonical/states/statistics.jl) | `purity`, `entropy`, `spectral_function` |
| [Change frames](../src/quantum/formalisms/canonical/transformations/frames.jl) and [expand by degree](../src/quantum/formalisms/canonical/transformations/series.jl) | `transform`, `frame_transform`, `lie_transform` |
| [Rotate and filter](../src/quantum/formalisms/canonical/transformations/rotating_frames.jl) a finite sum of [harmonics](../src/quantum/formalisms/canonical/transformations/harmonics.jl) | `rotating_frame`, `rwa` |
| [Solve a block transformation](../src/quantum/formalisms/canonical/transformations/schrieffer_wolff.jl) with [operator transitions](../src/quantum/formalisms/canonical/transformations/transitions.jl), [finite matrices](../src/quantum/formalisms/canonical/transformations/finite_sw.jl), [harmonic drives](../src/quantum/formalisms/canonical/transformations/driven_sw.jl) or [selected occupations](../src/quantum/formalisms/canonical/transformations/occupation_sw.jl) | `schrieffer_wolff`, `SchriefferWolffResult` |
| [Draw maps](../src/display/diagrams.jl) and [inspect structure](../src/display/structure_diagrams.jl) | `diagram`, `tikz`, `structure_diagram`, `mermaid` |

## Functions shared across files

These are useful paths to follow before moving a definition. Julia
dispatch chooses the implementation based on the input types.

| Starting call | Path through the implementation | Behavior to preserve |
| --- | --- | --- |
| `QExpr{F}` | The constructor calls `expression_metadata(F, method, arguments)`. The [canonical implementation](../src/quantum/formalisms/canonical/expressions.jl) caches participating systems and specializes `quantum_argument_identity`. | Keep one type parameter. A closed overlap can carry system information even with no open endpoints. Equality and hashing use the same comparison key. |
| `@algebra` | The core macro calls `algebra_declaration`. Package assembly supplies the default to [selector resolution](../src/quantum/interface.jl), which dispatches explicit declarations to `quantum_algebra_macro`. The shared constructor calls `compile_quantum_algebra` for the selected formalism. [Canonical rules](../src/quantum/formalisms/canonical/algebras/rules.jl) implement this hook for Hilbert spaces. | Keep the public binding local to each instance and prepare rules once. |
| `expectation` and `squared_norm` | The measurement wrappers build products. `simplify_quantum` tries `contract_quantum_scalar` before choosing `simplify_local_quantum` or `simplify_joint_quantum`. | Keep the wrappers short and avoid building tensor maps for scalar contractions. |
| `generate_map` | [Canonical products](../src/quantum/formalisms/canonical/products.jl) select `interpret_canonical` or `generate_joint_map` in [joint realization](../src/quantum/formalisms/canonical/realization.jl). | Generate one formal map on request. Preserve pairings and actual operator domains. |
| `rewrite_once` and `substitute` | [Direct substitution](../src/quantum/formalisms/canonical/transformations/substitution.jl) replaces all matches in one pass. Scoped calls select compatible facts and use the core `rewrite_step`. | Only an equation can transfer guarantees into the returned scope. |
| `order_operators` | `operator_exchange` consults prepared laws via `quantum_rule_candidate`. The driver reuses `expand`, `expansion_term_count`, `OrderedQuantumWord` and `collect_coefficients` from C1. | Keep the requested order local. Distinguish an unknown correction from zero. |
| `operator_matrix` | `prepare_matrix_states` selects labels, `quantum_matrix_elements` builds the table and `simplify` evaluates each complete product. | A cutoff applies after the full expression acts. |
| `tr` and `ptrace` | The [trace evaluator](../src/quantum/formalisms/canonical/representations/trace.jl) uses local algebra declarations and complete finite bases. [Subsystem reduction](../src/quantum/formalisms/canonical/representations/partial_trace.jl) contracts the selected local words. | Preserve the original support through simplification. A closed overlap contributes a scalar, while an implicit identity contributes the system dimension. |
| `resolution` and `Base.sum` | `complete_resolution_labels` and `expand` use `enumerate_finite_labels!` to traverse dependent domains. Explicit projections and operator matrices use `selected_family_labels`. `orthonormal_dyad_sum` checks projector evidence. | A finite selection alone cannot justify replacing a sum by the identity. |

## Organization review

**Agreed direction.** Keep `core/` separate for possible extraction as
its own package. Put canonical mechanics in `quantum/formalisms/canonical/`.
Each formalism depends on the shared quantum interface and core. Both
must work with the formalism omitted. The [formalism boundary](quantum/formalisms.md#formalism-boundary)
describes how `QExpr{F}` delegates metadata and comparison. The
[algebra boundary](quantum/algebras_and_families.md#algebra-boundary)
assigns binding and reuse to `QAlgebra{F}` and the declaration vocabulary,
rule compilation and mathematical realization to each formalism.

**Current layout.** The tree shows the main entry points and directories.
The table above counts all files.

~~~text
src/
├── SymbolicQuantumTheory.jl
├── core/
├── display/
└── quantum/
    ├── interface.jl
    ├── expressions/
    ├── algebras/
    ├── algorithms/
    └── formalisms/
        └── canonical/
            ├── canonical.jl
            ├── states/
            ├── algebras/
            ├── representations/
            ├── simplification/
            ├── transformations/
            └── display/
~~~

The package entry point selects the bundled formalisms. Each formalism
owns its includes. Move a transformation into shared code when its
implementation can operate on `QExpr{F}` using only the shared interface.

### Findings

1. **Finite representations share label selection and table construction.**
   [Finite label helpers](../src/quantum/formalisms/canonical/states/finite_labels.jl)
   handle enumeration and validation. [Matrix label selection](../src/quantum/formalisms/canonical/representations/matrix_labels.jl)
   adds default orders and joint selections. [Table construction](../src/quantum/formalisms/canonical/representations/tables.jl)
   supplies `quantum_matrix_elements` and `map_rows_cols` to both coordinate
   and operator calculations. Each operation decides when completeness is
   required. A partial selection gives a projector or a table of entries.
   A coordinate change needs a complete basis.
2. **Each formalism owns its declaration syntax and compilation.**
   [The public macro](../src/core/algebra/algebras.jl) delegates selection
   through an extension point. [Shared bindings](../src/quantum/algebras/algebras.jl)
   preserve the caller namespace, captured parameters and instance equality.
   The [canonical parser](../src/quantum/formalisms/canonical/algebras/parser.jl)
   handles operator and family sections. [Action lowering](../src/quantum/formalisms/canonical/algebras/actions.jl)
   translates canonical actions to core maps.
3. **Automatic simplification and explicit transformations have different contracts.**
   `QExpr` equality groups independent systems. `same_rewrite_order`
   checks the written order, and `same_quantum_rule_form` checks the
   defining leaves before reusing a prepared rule. Preserve all three.
   [Automatic simplification](../src/quantum/formalisms/canonical/simplification/entrypoints.jl)
   routes complete products to [joint reduction](../src/quantum/formalisms/canonical/simplification/joint.jl)
   or [local reduction](../src/quantum/formalisms/canonical/simplification/local.jl).
   [Basis actions](../src/quantum/formalisms/canonical/simplification/basis_actions.jl)
   apply the selected system's declared rules. Explicit [expansion](../src/quantum/formalisms/canonical/transformations/expansion.jl)
   and [ordering](../src/quantum/formalisms/canonical/transformations/ordering.jl)
   reuse endpoint and domain checks. A permitted exchange alone does
   not tell `simplify` to reorder a product.
4. **Shared display loads with core alone.**
   [Map rendering](../src/display/diagram_display.jl) uses
   [labels](../src/display/labels.jl) and [scalar formatting](../src/display/latex_scalars.jl).
   The map space or point constructor selects any specialized notation.
   [Canonical adapters](../src/quantum/formalisms/canonical/display/diagram_adapters.jl)
   supply ket and bra labels and forward quantum diagram requests through
   `generate_map`. [Dirac notation](../src/quantum/formalisms/canonical/display/dirac.jl)
   and [bound sum rendering](../src/quantum/formalisms/canonical/display/sums.jl)
   live alongside these adapters.

### Completed stages

In the table, `canonical/` means `src/quantum/formalisms/canonical/`.

| Order | Location | Contents and check |
| --- | --- | --- |
| 1 (done) | `quantum/expressions/` and `canonical/` | Extract metadata and comparison from [QExpr](../src/quantum/expressions/qexpr.jl). [Isolation tests](../test/quantum/expressions/shared.jl) load actual core and shared sources with two small test formalisms. |
| 2 (done) | `quantum/algebras/` and `canonical/algebras/` | Separate shared binding from canonical declarations, rule preparation and lowering. Preserve [formalism selection](../test/quantum/canonical/formalism_selection.jl). [Isolation tests](../test/quantum/algebras/shared.jl) exercise a second formalism with canonical mechanics omitted. |
| 3 (done) | `canonical/states/` and `canonical/representations/` | Group family domains, label validation, overlaps, resolutions and coordinate tables. Check [basis changes and partial selections](../test/quantum/canonical/basis_change.jl), [operator matrices](../test/quantum/canonical/operator_matrices.jl) and [dependent labels](../test/quantum/canonical/sums.jl). |
| 4 (done) | `canonical/simplification/` and `canonical/transformations/` | Separate automatic reduction and scalar contraction from requested rewrites, expansion, ordering and sums. Check [restricted domains](../test/quantum/canonical/transformations.jl), [ordering derivations](../test/quantum/canonical/ordering.jl) and allocations. |
| 5 (done) | `display/` and `canonical/display/` | [Load core and display alone](../test/core/maps/shared_display.jl). Verify [canonical notation](../test/quantum/canonical/display.jl), plain text, centered LaTeX, Mermaid and TikZ. Keep Mermaid registration in the IJulia extension. |

Leave core tensor constructions in place.
Update source links as files move. Run the full regression suite and
ambiguity check after each group. Compare warm allocations with the
[joint measurement benchmark](../benchmark/joint_measurement.jl) and the
six-factor expansion in the [transformation tests](../test/quantum/canonical/transformations.jl).
Any export changes deserve their own compatibility review.
