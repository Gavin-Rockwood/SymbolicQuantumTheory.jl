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
| `src/quantum/algorithms/` | 7 | Shared commutator closure, verified recurrences, exact exponential action and perturbation recurrences |
| `src/quantum/procedures/` | 4 | Procedure definitions, parameter history, storage and loading |
| `src/quantum/formalisms/canonical/` | 10 | Canonical entry point, atoms, expression metadata, roles, paths, local scalar and domain checks, interpretation, realization and measurements |
| `src/quantum/formalisms/canonical/algebras/` | 10 | Canonical parser, constructors, operator families, indexed relations, joint bindings, identities, rule preparation and action lowering |
| `src/quantum/formalisms/canonical/many_body/` | 8 | Occupation models, exchange phases, braid words, sparse occupations, indexed relations, symbolic site sums, particle counts and sector selections |
| `src/quantum/formalisms/canonical/states/` | 13 | Label identity, Kronecker deltas, domains, state families, indexed eigenstates, spectral sums, finite selections, overlaps, resolutions, density operators and statistics |
| `src/quantum/formalisms/canonical/representations/` | 7 | Table construction, coordinate changes, matrix label order, operator matrices, symbolic diagonal sums, traces and subsystem reductions |
| `src/quantum/formalisms/canonical/simplification/` | 12 | Public entry points, shared context, scheduler, validation, rule matching, basis actions, local and joint reduction, component traversal, contraction and assembly |
| `src/quantum/formalisms/canonical/operator_functions/` | 6 | Operator powers, formal sine, cosine and exponential, eigenstate actions and Taylor polynomials |
| `src/quantum/formalisms/canonical/transformations/` | 25 | Transformation checks, expansion, selection, coefficients, parameter extraction, substitution, ordering, bound sums, frames, harmonics, rotating-wave approximation, perturbation and Schrieffer–Wolff calculations |
| `src/quantum/formalisms/canonical/display/` | 7 | Dirac notation, multiline equations, scalar factors, algebra summaries, diagram adapters and bound sum rendering |

Counts exclude subdirectories. Of 165 source files, nine load directly
from the module entry point. [Core](../src/core/core.jl) loads 40 files
and [shared display](../src/display/display.jl) loads nine.
[Shared algorithms](../src/quantum/algorithms/algorithms.jl) and
[procedures](../src/quantum/procedures/procedures.jl) have their own
entry points. [Canonical mechanics](../src/quantum/formalisms/canonical/canonical.jl)
loads 80 files directly. Its algebra, display and perturbation entry
points load the remaining 17 files in that formalism.

[Core algebra summaries](../src/display/algebras.jl) provide the shared
layout. [Quantum summaries](../src/quantum/algebras/display.jl) show the
formalism and member groups. [Canonical mechanics](../src/quantum/formalisms/canonical/display/algebras.jl)
adds operator properties, family signatures and rule previews.

## Public API by task

The table groups constructors, properties, constants and macros by task.
Shared functions have methods in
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
| [Declare indexed relations](../src/quantum/formalisms/canonical/algebras/indexed_relation_parser.jl) | `@commutators`, `@relations` and `@when` inside `@algebra` |
| [Interpret paths](../src/quantum/formalisms/canonical/products.jl) and [generate joint maps](../src/quantum/formalisms/canonical/realization.jl) | `interpret`, `generate_map`, `quantum_role`, `ket_vector` |
| [Form commutators and anticommutators](../src/quantum/algebras/algebras.jl) | `commutator`, `anticommutator` |
| [Inspect the operators generated by repeated commutation](../src/quantum/algorithms/commutator_closure.jl) | `commutator_closure`, `CommutatorClosureResult` |
| [Expand an operator cosine, sine or exponential about zero](../src/quantum/formalisms/canonical/operator_functions/series.jl) | `power_series` |
| [Select subexpressions and summands](../src/quantum/formalisms/canonical/transformations/selection.jl) and [keep or remove matches](../src/quantum/formalisms/canonical/transformations/set_zero.jl) | `find`, `@...`, `terms`, `coefficient`, `set_zero`, `keep_only` |
| [Expand products](../src/quantum/formalisms/canonical/transformations/expansion.jl), [factor sums](../src/quantum/formalisms/canonical/transformations/coefficients.jl) and [order operators](../src/quantum/formalisms/canonical/transformations/ordering.jl) | `expand`, `factor_left`, `factor_right`, `order_operators` |
| [Inspect symbolic indices](../src/quantum/formalisms/canonical/transformations/sums.jl), [contract deltas](../src/quantum/formalisms/canonical/states/delta.jl) and [resolve a basis](../src/quantum/formalisms/canonical/states/resolutions.jl) | `free_indices`, `IndexMembership`, `delta`, `rename_index`, `resolution` |
| [Declare indexed modes](../src/quantum/formalisms/canonical/many_body/modes.jl) and [infer sum domains](../src/quantum/formalisms/canonical/many_body/sums.jl) | `multiparticle`, `FermionModes`, `BosonModes`, `sum(A, (i, σ))` for families such as `@operator c(i ∈ 1:L, σ ∈ (-1, 1))` |
| [Infer particle totals and changes](../src/quantum/formalisms/canonical/many_body/particles.jl) and [select matrix blocks](../src/quantum/formalisms/canonical/many_body/sectors.jl) | `particle_number(ψ)`, `particle_change(A)`, `sector(b, 2)`, `sector(b, 0:2)`, `length(s)`, `occupation_labels(s)` |
| [Declare unitary braid generators](../src/quantum/formalisms/canonical/many_body/braids.jl) | `chain = BraidOperators(:chain, n)`, `chain.B[i]`, `chain.B[i]'` |
| [Relate bases](../src/quantum/formalisms/canonical/states/overlaps.jl), [change coordinates](../src/quantum/formalisms/canonical/representations/basis_change.jl) and [compute matrices](../src/quantum/formalisms/canonical/representations/operator_matrices.jl) | `with_overlaps`, `basis_change`, `change_basis`, `overlap_matrix`, `operator_matrix` |
| [Compute pure-state measurements](../src/quantum/formalisms/canonical/measurements.jl) | `measurement`, `expectation`, `squared_norm`, `unit_phase`, `UnitModulus`, `AtMost` |
| [Trace a map](../src/core/algebra/trace.jl) or [quantum operator](../src/quantum/formalisms/canonical/representations/trace.jl), [form a diagonal sum](../src/quantum/formalisms/canonical/representations/trace_sum.jl) and [check density operators](../src/quantum/formalisms/canonical/states/density.jl) | `Spec`, `tr`, `density`, `density_conditions` |
| Trace out [indexed tensor keys](../src/core/algebra/trace.jl) or [quantum systems](../src/quantum/formalisms/canonical/representations/partial_trace.jl) | `ptrace` |
| [Compute mixed-state statistics and finite functions of Hermitian operators](../src/quantum/formalisms/canonical/states/statistics.jl) | `purity`, `entropy`, `spectral_function` |
| [Change frames](../src/quantum/formalisms/canonical/transformations/frames.jl) and [expand by degree](../src/quantum/formalisms/canonical/transformations/series.jl) | `transform`, `frame_transform`, `lie_transform` |
| [Rotate and filter](../src/quantum/formalisms/canonical/transformations/rotating_frames.jl) a finite sum of [harmonics](../src/quantum/formalisms/canonical/transformations/harmonics.jl) | `rotating_frame`, `rwa` |
| [Solve a block transformation](../src/quantum/formalisms/canonical/transformations/schrieffer_wolff.jl) with [operator transitions](../src/quantum/formalisms/canonical/transformations/transitions.jl), [finite matrices](../src/quantum/formalisms/canonical/transformations/finite_sw.jl), [harmonic drives](../src/quantum/formalisms/canonical/transformations/driven_sw.jl) or [selected occupations](../src/quantum/formalisms/canonical/transformations/occupation_sw.jl) | `schrieffer_wolff`, `SchriefferWolffResult` |
| [Declare indexed eigenstates](../src/quantum/formalisms/canonical/states/eigenstates.jl) and [compute perturbative corrections](../src/quantum/formalisms/canonical/transformations/perturbation.jl) | `eigenket`, `eigenvalue`, `perturbation`, `PerturbationResult` |
| [Build procedures](../src/quantum/procedures/procedures.jl), [extract parameters](../src/quantum/formalisms/canonical/transformations/parameterize.jl) and [record substitutions](../src/quantum/procedures/history.jl) | `@procedure`, `parameterize`, `ProcedureHistory`, `procedure_tree`, `procedure_bindings`, `save_procedure`, `load_procedure` |
| [Format expressions](../src/quantum/formalisms/canonical/display/equations.jl), [draw maps](../src/display/diagrams.jl) and [inspect structure](../src/display/structure_diagrams.jl) | `equation`, `diagram`, `tikz`, `structure_diagram`, `mermaid` |

## Functions shared across files

These are useful paths to follow before moving a definition. Julia
dispatch chooses the implementation based on the input types.

| Starting call | Path through the implementation | Behavior to preserve |
| --- | --- | --- |
| `QExpr{F}` | The constructor calls `expression_metadata(F, method, arguments)`. The [canonical implementation](../src/quantum/formalisms/canonical/expressions.jl) caches participating systems and specializes `quantum_argument_identity`. | Keep one type parameter. A closed overlap can carry system information even with no open endpoints. Equality and hashing use the same comparison key. |
| `@algebra` | The core macro calls `algebra_declaration`. Package assembly supplies the default to [selector resolution](../src/quantum/interface.jl), which dispatches explicit declarations to `quantum_algebra_macro`. The shared constructor calls `compile_quantum_algebra` for the selected formalism. [Canonical rules](../src/quantum/formalisms/canonical/algebras/rules.jl) implement this hook for Hilbert spaces. | Keep the public binding local to each instance and prepare rules once. |
| `expectation` and `squared_norm` | The measurement wrappers build products. The scheduler calls `contract_quantum_expression` for both open and closed contractions. Unresolved expressions continue through the local or joint rewrite rules. | Keep the wrappers short and avoid building tensor maps for contractions. |
| `generate_map` | [Canonical products](../src/quantum/formalisms/canonical/products.jl) select `interpret_canonical` or `generate_joint_map` in [joint realization](../src/quantum/formalisms/canonical/realization.jl). | Generate one formal map on request. Preserve pairings and actual operator domains. |
| `rewrite_once` and `substitute` | [Direct substitution](../src/quantum/formalisms/canonical/transformations/substitution.jl) replaces all matches in one pass. Scoped calls select compatible facts and use the core `rewrite_step`. | Only an equation can transfer guarantees into the returned scope. |
| `order_operators` | `operator_exchange` consults prepared laws via `quantum_rule_candidate`. The driver reuses `expand`, `expansion_term_count`, `OrderedQuantumWord` and `collect_coefficients` from C1. | Keep the requested order local. Distinguish an unknown correction from zero. |
| `operator_matrix` | `prepare_matrix_states` selects labels, `quantum_matrix_elements` builds the table and `simplify` evaluates each complete product. | A cutoff applies after the full expression acts. |
| `tr` and `ptrace` | The [trace evaluator](../src/quantum/formalisms/canonical/representations/trace.jl) checks declared values and holds unknown traces. During simplification it shares [component traversal](../src/quantum/formalisms/canonical/simplification/contraction.jl) with [subsystem reduction](../src/quantum/formalisms/canonical/representations/partial_trace.jl). | Preserve trace existence and the original support. A closed overlap contributes a scalar. An implicit identity contributes the traced dimension or remains on the retained system. |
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
    ├── procedures/
    └── formalisms/
        └── canonical/
            ├── canonical.jl
            ├── states/
            ├── algebras/
            ├── many_body/
            ├── operator_functions/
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
   uses a [scheduler](../src/quantum/formalisms/canonical/simplification/scheduler.jl)
   with a shared [context](../src/quantum/formalisms/canonical/simplification/context.jl)
   and [validation checks](../src/quantum/formalisms/canonical/simplification/validation.jl).
   [Component traversal](../src/quantum/formalisms/canonical/simplification/contraction.jl)
   visits alternatives within each connected product. The same
   [local contraction](../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl)
   reduces open and closed words. [Assembly](../src/quantum/formalisms/canonical/simplification/contraction_assembly.jl)
   keeps the written order and boundaries of any remaining factors.
   [Basis actions](../src/quantum/formalisms/canonical/simplification/basis_actions.jl)
   apply the selected system's declared rules. Nested reductions share
   the remaining step count. A change in scope or assumptions gets a
   separate cache of evidence. Explicit [expansion](../src/quantum/formalisms/canonical/transformations/expansion.jl)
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
