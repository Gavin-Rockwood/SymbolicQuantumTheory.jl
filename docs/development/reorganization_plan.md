# Reorganization and fixes plan

**2026-12-10 · execution plan.** The live completion record is in
[migration progress](migration_progress.md). This document keeps the original
file mapping and proposed gates, along with the agreed `rewrite` policy. The pre-plan
baseline is **1,876 assertions in 70 testsets**, **11 standalone examples**, and
**71 notebook code cells** with **74 LaTeX outputs** and **182 Markdown math
fragments**. Record a fresh baseline before changing code if the workspace has
moved on. No implementation or new validation run is implied by this plan.

## Ownership rules

- Organize shared code by structure and purpose. Keep the ordinary `QExpr`, typed
  endpoint/signature core, algebra and state declarations, generic operations,
  native scalar functions, and series engine. Do not create another expression
  hierarchy or a parallel symbolic or model registry.
- Organize concrete physics by family. Each folder owns its declared operator and
  state rules, notation, and any genuinely family-specific model adapter. It may
  repeat small formulas to avoid depending on another family's implementation.
  Share a helper only when multiple callers truly share its contract. Add a
  built-in with a family-local entry point and a single explicit include, plus
  exports only if it needs new public names. A caller should still be able to
  declare an external family without changing the package.
- Keep **basis rewriting** (symbolic replacement of generators), **realization**
  (representing maps in an explicit model), and **frame changes** (ordered
  transformations with an optional connection term) separate. They preserve
  different information and already have different contracts.
- Use existing Symbolics and SpecialFunctions rules first. Keep package-owned
  symbolic functions in `src/functions/` with only the necessary construction,
  rebuild, differentiation and display methods. Keep shared `Algebra` and
  `EigenFamily` hooks small. The specialized CCR and Pauli solver bases remain
  opt-in assertions of those relations, not required knobs for a new family.

## File and responsibility map

Target names are proposed. Keep public Julia bindings and explicit includes
stable across each mechanical move. Split files by responsibility, not size.

| Current source | Proposed owner | Boundary to preserve |
| --- | --- | --- |
| `operations/representations.jl` | `operations/basis_rewriting.jl` | Own `rewrite`, the `to_ladder`/`to_quadrature` compatibility wrappers, and the single-pass converter. This is not a Hilbert-space realization. |
| `operations/functions.jl` | `operations/operator_functions.jl` | Operator powers, exponentials, and related operations. Scalar special functions stay in `functions/`. |
| `structure/representations.jl` | `representations/finite/{storage,matrix_representation}.jl` for `FrozenMatrix`/materialization and checked matrix representations; `structure/homomorphisms.jl` for `AlgebraHomomorphism` | Abstract relation-preserving maps have no numerical dependency. Put `compose(MatrixRepresentation, AlgebraHomomorphism)` on the realization side, after both types exist. |
| `structure/finite_maps.jl`; finite and composite model portions of `spaces/models.jl` | `representations/finite/{models,maps,composites}.jl` | Move finite dimensions, basis checks, concrete inclusion/projection/symmetry/duality/projector and trace implementations; retain `AbstractSpace`, signatures, base monoidal declarations and generic map interfaces in the core. Leave the legacy `support_model` dispatch and ordinary context bridge as thin adapters, with one owner for each method. |
| `spaces/fock_models.jl`, `structure/fock_maps.jl` | `representations/fock/{models,occupation_maps,lifts}.jl` | Keep finite occupation enumeration, matrices, parity checks and lifts together. Split exchange validation used by generic `QExpr` construction and typed tensor composition into a small interface/adapter loaded where required; preserve occurrence/statistics provenance and signed/graded behavior. |
| `geometry/sections.jl`, `geometry/representations.jl`, section/model builders in `geometry/models.jl` | `representations/sections/{models,sections,operators}.jl`; one explicit adapter for `OperatorRepresentation` | Preserve weighted inner products, measures, domains, and declared-vs-proved completion. Keep `Bundle`, `FiberModel`, `BaseMeasure`, abstract model contracts, and fiberwise/external bundle geometry with generic geometry. `SpaceRepresentation` bridges a model to a legacy space explicitly. |
| Fixed-typing portion of `structure/calculus.jl` | `calculus/fixed_typing.jl` and late model-specific dependency methods | Keep `check_fixed_typing` and dependency traversal for map endpoints, geometry, and model metadata. Move `series_depends(::FrozenMatrix, ...)` and similar model methods only after their signature types and `SeriesContext` are available. |
| Matrix/realization portion of `structure/calculus.jl` | `representations/finite/realization.jl` | `matrix_unit`, `realized_expression`, `realized_expand`, and concrete matrix exponential. Preserve matrix-unit identity, scalar coefficients outside atoms, exact endpoint checks, budgets and refusal to evaluate a symbolic matrix exponential numerically. |
| Finite state portion of `structure/calculus.jl` | `representations/finite/states.jl` | Finite ket/density constructors, model-explicit predicates, overlap, normalization, expectation. Leave abstract state and expectation fallbacks untouched. |
| Solver adapters from `structure/calculus.jl` | `perturbation/blocks/finite_adapter.jl` for `BlockDecomposition(model)`; `operations/occupation/finite_adapter.jl` for model-explicit occupation operations | Adapters depend on concrete models and the feature they extend; finite state/map code does not depend on a solver. |
| Public `differentiate` in `perturbation/time_dependent.jl` plus `operations/differentiation.jl` | Shared ordered derivative in `calculus/differentiation.jl`; `series/rules/derivative_fallback.jl` owns Taylor fallback policy | Separate operator derivative rules and fixed-typing checks from Taylor coefficient extraction and unresolved-derivative rejection. Keep result normalization and noncommuting exponential guards unchanged in the move. |
| Harmonic and frame portions of `perturbation/time_dependent.jl` | `calculus/{harmonics,frames}.jl` | Harmonic expression/collection and frame cleanup are not SW generator selection. Preserve both unitarity checks, connection sign, parameter/time independence and harmonic fallback behavior. Share the existing exact scalar cleanup by contract rather than replacing it with a different simplifier. |
| `HarmonicSolver` and time-dependent solver methods in `perturbation/time_dependent.jl` | `perturbation/solvers/harmonic.jl` plus occupation/transition-specific late methods alongside those solvers | Leave the generic time solver protocol and SW driver above specialization. Keep denominator conditions, resonance rejection, and time-independent unperturbed constraints. |
| `operations/{occupation_functions,multimode_occupations,mixed_transitions}.jl` | `operations/occupation/{functions,multimode,transition_algebra}.jl` | These implement specialized coefficient and word algebra, not SW. Retain semantic generator roles and matrix-sector conventions without reintroducing family-name checks. |
| `perturbation/{occupation_solver,transitions}.jl` | `perturbation/solvers/{occupation,transitions}.jl` | Solver policy, checked levels, transition projection, and residual conditions stay separate from the word algebra. Preserve public extension dispatch for `solve_generator` and `solve_time_generator`. |
| `theories/polynomial_modules.jl` | `geometry/affine/{polynomials,coordinates,modules}.jl` | Rational polynomial/ring maps, contravariant coordinate pullback, free-module maps and scalar restriction/base change are reusable geometry/algebra. `theories/` keeps `QuantumTheory`, records, state/locality declarations and uses public geometry APIs. This split does not add coefficient rings, schemes, sheaves or more general modules. |

Family-local realization adapters are optional. For example, a family can call a
public finite model constructor or supply a representation to it. Generic model
code must not import family formulas. `ContinuousSpace` and the bosonic Fock
convenience constructors may continue to compose their public default algebras.

## Dependency direction and load order

Aim for dependencies from declarations and signatures to expression/morphism
construction, then generic state and operator rules, then explicit model
realization and concrete family adapters. Generic calculus consumes those
interfaces and series rules. Perturbation solvers consume calculus, model
adapters and specialized occupation/transition operations, never the reverse.
Theory records and examples compose the supported APIs at the edge.

Julia includes still form one module. Move method bodies separately from changing
load order. Keep early definitions such as `Algebra`, `MapObject`, `Bundle`,
`StateSpaceModel` and `Signature` available to typed method definitions. Late
extension files can attach `series_depends(::StateSpaceModel, ::SeriesContext)`,
finite block constructors, or `solve_time_generator(::HarmonicSolver{...}, ...)`
after both interfaces exist. Keep scalar display hooks after their function heads.
Document temporary forward references and name their removal phase; do not add
parallel includes, redefinitions, automatic discovery, or package submodules to
break a file-order issue. Smoke-test each revised entry point in a fresh Julia
process so old definitions in the notebook cannot hide missing includes.

The actual seam to break is that differentiation, harmonic collection, and
frame transforms currently call `sw_context`, `sw_scalar`, `sw_normal`, and SW
coefficient helpers; finite realization and state code also use SW scalar cleanup.
First move the existing bodies without changing those calls. Then extract the
proven shared exact scalar and ordered coefficient operations to their generic
owners. Compare outputs and rejection boundaries before replacing temporary
forwarding helpers. Do not route abstract calculus through matrix evaluation or
let the finite/representation layer depend on Schrieffer–Wolff policy. Preserve
the separate `power_series` derivative fallback and public `differentiate`
validation, which happen to share ordered derivative mechanics today.

## Planned `rewrite` behavior fix

**What breaks today.** `rewrite` rejects all targets except `:ladder` and
`:quadrature` before consulting the algebra's callback. The canonical callback
also currently assumes every non-`:ladder` target means quadrature. A custom
family cannot publish a new symbolic basis through the public operation, and
removing just the central guard would allow unintended canonical conversion.

**Proposed small extension.** Add an optional algebra-owned declaration of
supported basis targets (an immutable tuple of `Symbol`s, such as `basis_targets`
on `Algebra`). Keep the existing `representation(generator, target)` callback
and constructor-style rebuilding. A declared target and `nothing` result mean
“recognized, leave this generator unchanged.” A target not declared by the
algebra is not offered to that callback, except for the historical names for a
callback using the compatibility adapter. Make canonical conversion branch
explicitly on both targets and return `nothing` otherwise. Historical names
remain accepted request vocabulary, not a limit on custom targets. An existing
callback that supplies no capability metadata keeps its behavior for those two
names. Do not introduce a global registry of family names or an expression node
for a rewrite request. Determine applicability from original generator nodes in
the same traversal as today; do not add scanning/substitution of scalar or state
payloads, binder-identity changes, or implicit operator embedding.

The table records the **recommended policy**, not shipped behavior. In
particular, strict rejection for *any* unsupported family in a mixed expression
would break partial rewrites. Use partial rewrites by default to preserve the
existing contract. Whether a separate strict-coverage option is useful is open
and outside this first fix; do not add it implicitly.

| Request on the original expression | Planned result and regression |
| --- | --- |
| Non-`Symbol` target, or `space` not an explicit supported space type | Argument error before callbacks or reconstruction. |
| Declared target with eligible generator and replacement | Rewrite that original generator once; validate signature, no revisit of the replacement. Test a custom `:diagonal`-style symbolic basis not known to core. |
| Declared target, but callback returns `nothing` for this generator (or leaves an already-native generator unchanged) | Recognized no-op for that generator, even when none is replaced. |
| Mixed expression, custom target declared for at least one selected algebra | Convert only eligible original generators belonging to recognizing algebras. Leave unsupported and unselected families unchanged. Verify unrelated factors and their typing. |
| Custom target not recognized by any selected algebra | Argument error, never an implicit fallback to another basis. A declaration on an **unselected** family does not count. |
| Explicit selection with no reached generators (for example a scalar, a state-only expression, or an absent selected space) | A target declared by the explicitly selected space is a no-op; unknown custom targets error. The selection never embeds or changes the signature. |
| No selection and no reached generators | Historical `:ladder`/`:quadrature` requests still no-op, including generic/scalar/typed inputs; a custom target has no authority and errors. |
| Historical `:ladder`/`:quadrature` with algebra(s) that have no corresponding conversion | Accept the request and skip unsupported algebras, preserving current no-op or partial behavior. `to_ladder`/`to_quadrature` retain their explicit `expand=true` option. |

Use exact space identity, not the printed name, for selectors. If declaration
ownership for new composite-space selections requires a different policy,
resolve it before implementation; do not silently expand composite selections
to their factors. The first fix preserves the current equality-based selector
and does not add a declaration just because a composite contains a supporting
component. Keep ordinary typed `represent` and explicit matrix realizations
separate from this generator-only API.

## Non-negotiable operation contracts

- `rewrite` and `substitute` are simultaneous, one-pass changes on the original
  tree. `substitute` prioritizes whole-node matches over descendants, never
  recursively changes inserted payloads, and rebuilds through constructors.
  Their visited payloads intentionally differ: package substitution handles
  scalar and label payloads, bound index capture and occurrence-specific state
  validators; basis rewriting follows existing quantum-expression children.
  Keep typed endpoint and central-scalar checks, capture avoidance, and exact
  replacement validation. No implicit distribution, term factoring, local
  simplification, or repeat-to-fixpoint pass. Shared `replace_once` could move
  from `algebra/simplify.jl` to the generic traversal owner as a mechanical
  change if proven neutral; keep the callers' distinct descent logic.
- `simplify` applies local rules and scalar cleanup within its contract; `expand`
  performs explicit ordered polynomial distribution and collection or selected
  realization. Do not resurrect `normalform`, add implicit commute/normal order,
  or teach a family callback to expand globally. Preserve operator grouping
  where structurally meaningful and bra/ket endpoints on typed zeros.
- Keep module name, UUID, public exports and call shapes, type and constructor
  identities, and model payload conventions. Do not promise compatibility for
  arbitrary serialized Julia ASTs, callbacks, raw metadata/internal fields, or
  random IDs across package versions. Inventory any deliberate compatibility
  change and document source-based reconstruction before claiming more.
- Keep existing parity, endpoint and fixed-fiber/transport guards, resource
  budgets and explicit representation boundaries. Preserve notebook users'
  cells, IDs, source, and aligned helper. Re-execute in a fresh process; update
  saved outputs only when needed and check actual KaTeX/XeLaTeX rendering.

## Staged execution and gates

Each item should be a small, reviewable checkpoint with a local rollback
boundary. Slice large moves into smaller checkpoints if necessary. Record the
files, before/after invariants, validation and residual gaps in
[migration progress](migration_progress.md). The checkpoints describe future
work, not completed edits or commits. In a later implementation, review each
move or fix as if it were its own local commit. If a gate fails, revert only that
checkpoint's patch or restore its temporary adapter; never reset pre-existing
workspace changes. Commit only when separately authorized.

| Phase | Change | Gate before advancing |
| --- | --- | --- |
| 0 · inventory | Record current exports/UUID, include order, docs paths and representative notebook sources. Capture baseline commands and timings. Identify live user changes before moving files. | Clean-process load and expected full test, example and notebook counts; separate baseline failures from later work. |
| 1 · name and locate | Rename the two misleading operation filenames and their includes. Update source links and no behavior. Lock down rewrite/substitute contracts with focused regression tests. | No export or behavioral diff. Existing accepted/rejected basis calls, one-pass and scoped substitution/rewrite tests, and examples pass. |
| 2 · basis extension | Implement the small declared-target capability and update canonical dispatch. Add a custom-family fixture and the policy matrix tests; land separately from file moves. | Historical calls and legacy custom callbacks retain behavior; unknown targets are never reinterpreted; signature/no-embedding, mixed scope and no-op cases pass. |
| 3 · concrete realizations | Move finite, Fock and section implementations one at a time; split mixed representation/calculus files and introduce late adapters where needed. Keep temporary forwarding helpers when required. | Fresh load for each move, finite endpoints/matrix units and model-explicit state tests, Fock cutoff/parity and mixed-statistics rejection tests, weighted sections/kernels, and finite/composite examples. |
| 4 · calculus and specialized solvers | Separate derivative rules, series fallback, frames/harmonics, and SW solver adapters into their owners. Group specialized occupation/transition word algebra and solver policy. Remove temporary reverse dependencies only after shared contracts have tests. | Existing frame signs, two-sided unitarity, fixed-fiber rejections, noncommutativity, symbolic phase and harmonic rejection, finite typed and legacy SW residuals, exact denominators and occupation parity limits all pass. No budget or acceptance-policy drift. |
| 5 · affine geometry | Split the polynomial/module file into geometry-owned ring, coordinate and module code. Update theory imports/includes and docs examples without expanding functionality. | Exact rational arithmetic, pullback direction and composition, base change/restriction, and theory-record examples pass. |
| 6 · phase-9 closeout | Audit public compatibility, saved-expression boundaries, phase-9 documentation and transitional helpers. Compare performance, then run all examples and notebook and write release notes for actual changes. | Full suite and registered standalone scripts pass; notebook runs from clean load with valid rendered formulas; relative source/docs links resolve, no stale public names; remaining unsupported features are documented. |

Phase-9 performance comparisons should use the same Julia version, project,
machine, and warmup policy for each checkout/checkpoint. Record load time
separately from warm operation time and allocations. Include a labeled basis
rewrite, ordered noncommutative expansion, finite realization or finite SW,
weighted section example, and the representative rational-frame case. Track
work limits and unchanged rejection cases as well as speed. Flag a material
regression rather than silently raising budgets or redefining the operation.

### Execution checklist

- [x] Capture clean baseline and snapshot the user's notebook sources/helper.
- [x] Complete mechanical moves separately from the generic basis behavior fix.
- [x] Keep one module and one owner for each method/type; remove temporary bridges
  only once their consumers use the intended interface.
- [x] Verify tests adjacent to each owner and compare representative mathematical
  results, endpoint signatures, and failure cases after each checkpoint.
- [x] Audit docs, source paths, examples, exported bindings and serialized-expression
  claims. Compare phase-9 measurements before and after.
- [x] Rerun full tests, all supported standalone scripts, and the notebook; inspect
  math and preserve aligned helper and user cells. Record counts and limitations.
- [x] Review before any further compatibility, derivation, or physics expansion.

Out of scope: deriving arbitrary expectations, overlaps, or representations from
algebra relations; introducing new algebra semantics or families; generic CAR
rewrites, continuous QFT, unbounded-domain proofs, or new affine/ring theory.
Existing canonical coherent expectations and angular state formulas remain
declared as they are. See the [future roadmap](future_roadmap.md) for capabilities
that need separate mathematical contracts.
