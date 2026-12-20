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
| `src/core/symbolic/` | 3 | Scalar integration, TermInterface and rule adapters |
| `src/core/constructions/` | 3 | Cartesian products, pullbacks and tensor spaces |
| `src/core/algebra/` | 15 | Linear structures, map algebras, analytic properties, tensor maps and finite traces |
| `src/display/` | 9 | Shared labels, scalar typesetting, map signatures, paths, structure graphs and rendering backends |
| `src/quantum/` | 1 | Shared formalism interface |
| `src/quantum/algebras/` | 1 | Shared `QAlgebra{F}` bindings, member access, reuse and formalism checks |
| `src/quantum/expressions/` | 1 | Shared `QExpr{F}` construction, arithmetic, comparison and plain text |
| `src/quantum/formalisms/canonical/` | 8 | Canonical entry point, expression metadata, roles, paths, interpretation, realization and measurements |
| `src/quantum/formalisms/canonical/algebras/` | 6 | Canonical parser, constructors, joint bindings, rule preparation and action lowering |
| `src/quantum/formalisms/canonical/states/` | 9 | Label identity, domains, state families, finite selections, overlap rules, resolutions and density operators |
| `src/quantum/formalisms/canonical/representations/` | 6 | Table construction, coordinate changes, matrix label order, operator matrices, traces and subsystem reductions |
| `src/quantum/formalisms/canonical/simplification/` | 5 | Rule matching, local and joint reduction, scalar contraction and joint properties |
| `src/quantum/formalisms/canonical/transformations/` | 7 | Transformation checks, expansion, coefficient collection, factoring, rewriting, ordering and bound sums |
| `src/quantum/formalisms/canonical/display/` | 4 | Dirac notation, diagram adapters and bound sum rendering |

Counts exclude subdirectories. Of 95 source files, six load directly from
the module entry point. [Core](../src/core/core.jl) loads 36 files,
[shared display](../src/display/display.jl) loads eight and
[canonical mechanics](../src/quantum/formalisms/canonical/canonical.jl)
loads 36. The canonical [algebra](../src/quantum/formalisms/canonical/algebras/algebras.jl)
and [display](../src/quantum/formalisms/canonical/display/display.jl)
entry points load five and three more files respectively.

## Public API by task

Each of the 171 exported names appears once below, including constructors,
properties, constants and the macro. Shared functions have methods in
several files. The links identify useful starting points.

| Task | Public names |
| --- | --- |
| [Describe spaces](../src/core/spaces.jl) and [structures](../src/core/structures.jl) | `AbstractSpace`, `Space`, `AbstractStructure`, `NoStructure`, `Property`, `hasstructure`, `structure`, `hasprop`, `belongs`, `satisfies`, `Point` |
| [Define and compose maps](../src/core/maps/maps.jl) | `AbstractFunctionSpace`, `MapSpace`, `Maps`, `Signature`, `AbstractMap`, `Map`, `domain`, `codomain`, `identitymap`, `factors`, `evaluate`, `Injective`, `Membership` |
| [Scope assumptions](../src/core/relations.jl) and [rewrite](../src/core/rewriting.jl) | `Assumption`, `Equation`, `RewriteRule`, `Relations`, `extend`, `rewrite_once`, `substitute` |
| [Check domains](../src/core/domains.jl) | `ConditionStatus`, `Established`, `Contradicted`, `Unresolved`, `Not`, `condition_status`, `domain_requirements`, `domain_conditions` |
| [Use symbolic scalars](../src/core/symbolic/scalars.jl) | `guarded_divide`, `ScalarQuotient`, `Nonzero`, `symbolic_rewrite_once` |
| [Build Cartesian products](../src/core/constructions/products.jl) | `×`, `ProductSpace`, `productspace`, `productpoint`, `projection`, `pairing`, `simplify_projection` |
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
| [Specify label domains](../src/quantum/formalisms/canonical/states/domains.jl) and [state families](../src/quantum/formalisms/canonical/states/state_families.jl) | `HalfIntegers`, `ℤ`, `ℕ₀`, `StateFamily`, `EigenFamily`, `eigenket`, `with_family` |
| [Interpret paths](../src/quantum/formalisms/canonical/products.jl) and [generate joint maps](../src/quantum/formalisms/canonical/realization.jl) | `interpret`, `generate_map`, `quantum_role`, `ket_vector` |
| [Form commutators and anticommutators](../src/quantum/algebras/algebras.jl) | `commutator`, `anticommutator` |
| [Expand products](../src/quantum/formalisms/canonical/transformations/expansion.jl), [factor sums](../src/quantum/formalisms/canonical/transformations/coefficients.jl) and [order operators](../src/quantum/formalisms/canonical/transformations/ordering.jl) | `expand`, `factor_left`, `factor_right`, `order_operators` |
| [Bind indices](../src/quantum/formalisms/canonical/transformations/sums.jl) and [resolve a basis](../src/quantum/formalisms/canonical/states/resolutions.jl) | `bound_sum`, `rename_index`, `resolution` |
| [Relate bases](../src/quantum/formalisms/canonical/states/overlaps.jl), [change coordinates](../src/quantum/formalisms/canonical/representations/basis_change.jl) and [compute matrices](../src/quantum/formalisms/canonical/representations/operator_matrices.jl) | `with_overlaps`, `basis_change`, `change_basis`, `overlap_matrix`, `operator_matrix` |
| [Compute pure-state measurements](../src/quantum/formalisms/canonical/measurements.jl) | `measurement`, `expectation`, `squared_norm`, `unit_phase`, `UnitModulus`, `AtMost` |
| [Trace a map](../src/core/algebra/trace.jl) or [quantum operator](../src/quantum/formalisms/canonical/representations/trace.jl) and [check density operators](../src/quantum/formalisms/canonical/states/density.jl) | `tr`, `density`, `density_conditions` |
| [Trace out selected systems](../src/quantum/formalisms/canonical/representations/partial_trace.jl) | `ptrace` |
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
| `rewrite_once` and `substitute` | The quantum overloads select compatible facts. The core `rewrite_step` calls specialized `rewrite_at_root` and `rewrite_within_operation` methods. | Only an equation can transfer guarantees into the returned scope. |
| `order_operators` | `operator_exchange` consults prepared laws via `quantum_rule_candidate`. The driver reuses `expand`, `expansion_term_count`, `OrderedQuantumWord` and `collect_coefficients` from C1. | Keep the requested order local. Distinguish an unknown correction from zero. |
| `operator_matrix` | `prepare_matrix_states` selects labels, `quantum_matrix_elements` builds the table and `simplify` evaluates each complete product. | A cutoff applies after the full expression acts. |
| `tr` and `ptrace` | The [trace evaluator](../src/quantum/formalisms/canonical/representations/trace.jl) uses local algebra declarations and complete finite bases. [Subsystem reduction](../src/quantum/formalisms/canonical/representations/partial_trace.jl) contracts the selected local words. | Preserve the original support through simplification. A closed overlap contributes a scalar, while an implicit identity contributes the system dimension. |
| `resolution` and `bound_sum` | `complete_resolution_labels` and `expand` use `enumerate_finite_labels!` to traverse dependent domains. Explicit projections and operator matrices use `selected_family_labels`. `orthonormal_dyad_sum` checks projector evidence. | A finite selection alone cannot justify replacing a sum by the identity. |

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
   [Automatic simplification](../src/quantum/formalisms/canonical/simplification/local.jl)
   applies declared rules. Explicit [expansion](../src/quantum/formalisms/canonical/transformations/expansion.jl)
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
