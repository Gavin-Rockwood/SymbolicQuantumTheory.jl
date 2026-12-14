# Backend migration progress

Updated 2026-12-10. This is the working checklist for the
[full migration plan](bundle_backend_migration.md), not a claim that every proposed
capability is implemented.

## Completed checkpoints

- [x] Phases 0–2: typed QExpr morphisms, explicit context capabilities, ordered
  products, algebra presentations, scoped rewrites, checked representations.
- [x] Initial phases 3–4: geometric/analytic construction records, finite weighted
  sections and maps, model-backed single-space adapters, checked spin realization.
  Continuous completion and operator domains remain declarations.
- Previous checkpoint validation: 1,269 assertions, 7 scripts, 56 notebook code
  cells and 61 aligned LaTeX outputs.

## Phase 5 — finite composite structures (verified)

- [x] Explicit model/support occurrences; repeated copies remain distinct.
- [x] Ordered finite tensor and direct-sum models and rectangular maps.
- [x] Explicit symmetric capability; associators, unitors and finite duality.
- [x] Inclusions/projections, local embeddings, checked sectors versus formal labels.
- [x] Partial trace with explicit finite factorization and trace contract.
- [x] Ordinary legacy tensor adapter; preserve existing notation and calculations.
- [x] Final combined tests, scripts and refreshed notebook outputs.

Validation: 1,356 assertions across 45 testsets; all 8 example scripts pass.
The notebook has 58 executed code cells and 63 aligned LaTeX outputs.
`git diff --check` passes.

## Phase 6 — finite Fock/statistics checkpoint (verified)

- [x] Explicit bosonic/fermionic occupation models and finite domains.
- [x] CAR/Jordan–Wigner oracle and boundary-aware truncated CCR tests.
- [x] Parity strings, signed exchange, and guarded ordinary tensor/legacy paths.
- [x] Finite Γ and dΓ lifts; rectangular maps and negative domain tests.
- [x] Fermionic direct-sum/tensor equivalence; bosonic cutoff-subspace isometry.
- [x] Non-involutive finite phase braid and braid-relation test.
- [x] Final combined regression, example and notebook verification.

Validation: 1,462 passing assertions across 48 testsets; all 9 example
scripts pass. The notebook has 60 executed code cells and 65 aligned LaTeX outputs.
`git diff --check` passes.

## Phase 7 — supported calculus/solver migration (verified)

- [x] Fixed-object formal exponentials, series, derivatives and tensor calculus.
- [x] Shared ambient-object protocol; explicit finite normal forms and matrix units.
- [x] Finite states, model-explicit inspections, density checks, expectations and
  occupation functions.
- [x] Shared static/harmonic SW and frame drivers with model-backed block maps.
- [x] TermInterface/substitution/display support and typing/parity preservation.
- [x] Variable-fiber rejection and explicit legacy-specialization boundaries.
- [x] Final combined regression, scripts and refreshed notebook outputs.

Validation: 1,549 passing assertions across 51 testsets; all 10 example
scripts pass. The notebook has 62 executed code cells and 67 aligned LaTeX
outputs. `git diff --check` passes.

## Phase 8 — theory records and finite extensions (verified)

- [x] Optional theory geometry, representation and state-space records; explicit
  separation of mechanics history and configuration roles.
- [x] Finite positive algebraic states without representation rules leaking into
  the abstract algebra; local lattice occurrences and embeddings.
- [x] Declared smeared test span and CCR strategy; checked finite frame transport
  and its connection term in pulled-back derivatives.
- [x] Composable finite region inclusions, with locality declared separately.
- [x] Rational polynomial maps, contravariant coordinate pullback, semilinear free
  module maps, scalar restriction and base change without implicit adjoints.
- [x] Extension guide, runnable example, notebook examples and future roadmap.
- [x] Final regression, scripts and refreshed notebook outputs.

Validation: 1,627 passing assertions across 56 testsets; all 11 example scripts
pass. The notebook has 64 executed code cells and 69 aligned LaTeX outputs.
The established aligned display helper is unchanged. Local documentation links
and `git diff --check` pass.

## Operator-basis API and presentation

`rewrite(expr; basis=:ladder|:quadrature, space=nothing)` and dictionary
`substitute` share a one-pass match/rebuild primitive. Original nodes are matched
before descending; inserted replacements and newly rebuilt parents are not
matched again. Enclosing operations rerun through their constructors. No extra
simplification, expansion, normalization, or common-factor extraction runs.
Bound-index capture avoidance and typed morphism checks remain in substitution.

The quadrature number operator retains `(x^2+p^2-I)/2` because that is its declared
replacement. `expand` and `simplify` are explicit follow-up calculations.
This supersedes the earlier normalization/factoring default. `rewrite` has no
`expand` keyword; only the legacy conversion wrappers retain their historical
explicit distribution option.

Operator symbols carry hats in plain text and LaTeX. Simple coefficients omit
redundant parentheses; scalar sums, operator sums, and nested product groupings
remain explicit. State labels, identity notation, and the notebook's aligned
display helper are preserved.

- [x] Final one-pass regression and notebook refresh.

Validation: 1,700 assertions across 60 testsets pass, including 21 new one-pass
checks. The oscillator script and all 65 notebook code cells pass. The 70 math
outputs (69 aligned) are refreshed; the aligned display helper is unchanged.
The Hamiltonian example explicitly separates substitution, normalization, and
scalar simplification, and asserts that its final residual is zero.

## Local simplification and ordered expansion

The sole public polynomial expansion entry point is `expand`; its implementation,
internal helpers, source/test filenames and maintained callers use the new name.
There is no compatibility alias for the removed API.

`simplify` now uses one bounded local-rule traversal for both backends. Typed
morphisms accept scoped `RewriteStrategy` rules, including whole-node trusted
callbacks, without delegating to polynomial expansion. Scalar cleanup, local
structural identities, endpoint/presentation checks, cycle detection and work
limits are retained. `expand` handles distribution, ordered word collection and
explicit finite realizations. Neither operation promises universal normal ordering.

- [x] Shared local simplification contract and renamed public expansion API.
- [x] Local strategy, whole-node callback, context rejection and budget tests.
- [x] Documentation and notebook comparison of local versus expanded expressions.
- [x] Combined regression: 1,752 assertions across 61 testsets; all 11 example
  scripts pass. Refreshed all 66 notebook code cells (71 math outputs, including
  70 aligned outputs); the aligned display helper is unchanged.

### State-action follow-up

Legacy bra and ket actions now participate in ordered expansion without changing
their endpoints. Shared analytic endomorphism checks still apply to commutators
and solvers. Local simplification can apply a known powered state action one
step at a time without distributing general powers. Symbolic imaginary factors
receive a TeX delimiter, and known unit phases display in exponential form
without changing their native scalar arithmetic. The two affected notebook
outputs were refreshed with the aligned helper unchanged.

Verification: 1,789 assertions across 63 testsets pass. The two refreshed
notebook outputs match their focused executions. `git diff --check` passes.

### Notebook display audit

Scoped operator labels and occupation powers now separate their superscripts,
and typed and legacy sums share the same sign formatting. All 68 code cells
were rerun from a clean Julia session and the aligned helper was unchanged.
KaTeX 0.16.47 and XeLaTeX accepted all 73 math outputs and 178 Markdown math
fragments. The saved notebook has no traceback outputs. All 1,798 assertions
across 64 testsets pass, and `git diff --check` is clean.

### Continuous delta arguments

Continuous deltas now keep the measure and an actual scalar difference, so
coincident position and momentum labels give formal `δ(0)` at construction.
Substitution preserves the real-valued symbolic delta without evaluating it.
The notebook's position overlap output was refreshed without changing its cell.
All 1,813 assertions across 65 testsets pass, and KaTeX and XeLaTeX accept the
updated notebook math.

### Symbolic function collection

`src/functions/` now owns the public formal `DiracDelta` and `KroneckerDelta`
heads and their Symbolics integration. Dirac derivatives keep their measure,
and the legacy `delta` adapter still dispatches according to the measure.
SpecialFunctions is a direct dependency and uses the existing Symbolics rules.
The [function guide](../src/symbolic_functions.md) describes the API and extension
pattern. All 71 notebook code cells ran successfully, and KaTeX and XeLaTeX
accepted the 74 LaTeX outputs and 182 Markdown math fragments.
All 1,851 assertions across 67 testsets pass, and `git diff --check` is clean.

### Family ownership

Canonical and bosonic CCR, angular momentum, and Pauli declarations now live
under `src/families/`. Family-local callbacks supply state actions, expectations,
and generator notation. The generic occupation and transition solvers use
opt-in ordered generator roles rather than family names. Public constructors
and their existing formulas are unchanged. The [family extension guide](../src/family_extensions.md)
shows how to add a family without touching generic dispatch.

The guide example and all 11 standalone scripts passed. All 71 notebook code
cells reran successfully, with 74 LaTeX outputs and 182 Markdown fragments
accepted by KaTeX and XeLaTeX. The notebook's saved sources, outputs, and aligned
helper were left unchanged. All 1,876 assertions across 70 testsets pass, and
`git diff --check` is clean.

### Scalar quantum expressions

Complete overlaps and traces now keep a scalar quantum boundary until explicit
`collapse_scalars`. Sesquilinear simplification and declared resolutions use
bounded quantum rules; an indexed overlap multiplying a bra stays bra-valued.
Unresolved legacy overlaps collapse to ordered symbolic `𝕆` calls that retain
the original states. See the [scalar expression plan](scalar_expressions_plan.md)
for that checkpoint's scope. The broader reorganization was implemented separately
and is documented below.

The full architecture suite passed 1,945 assertions across 73 testsets and
all 11 standalone examples. The subsequent scalar-unit display adjustment
passed 271 focused assertions across eight testsets. On that final version,
71 notebook cells executed and KaTeX/XeLaTeX accepted 76 LaTeX outputs and
182 Markdown math fragments. The symbolic-functions assertion now uses
explicit collapse, and the new scalar demonstration has its own introduction.
All other cell sources, IDs, and the aligned display helper were preserved.

## Next implementation handoff

[Reorganization and fixes plan](reorganization_plan.md) (2026-12-10) is the
original ownership map and gate checklist for the phase-9 closeout.

- [x] Plan phase 0. The isolated pre-move snapshot passed 1,948 assertions in
  73 testsets. Public bindings and representative baseline performance were recorded.
- [x] Plan phases 1–2. Renamed the operation files, then added algebra-declared
  basis targets separately. The 169 focused assertions included the one-pass,
  selector, partial-conversion, unsupported-target, and scalar tests.
- [x] Plan phases 3–5 integration gate. Realizations, calculus, solver ownership,
  and affine geometry have been split. The geometric, Fock, typed-calculus, and
  theory examples passed their independent smoke runs. The complete integrated
  suite passed 1,969 assertions in 74 testsets.
- [x] Plan phase 6 closeout. Package UUID and all 235 public name entries
  match the isolated baseline. All 11 standalone examples and the 71-cell
  notebook replay passed. KaTeX and XeLaTeX accepted all 76 rendered LaTeX
  outputs and 182 Markdown math fragments. The checked-in notebook was left untouched.
  The renamed basis and scalar test paths passed 169 focused assertions.

## Phase 9 — compatibility, documentation, and release checkpoint (verified)

The API and documentation link audit, source cleanup, reproducible
[matched performance comparison](benchmarks/phase9_results.md), full example and
notebook validation, and [pre-1.0 release notes](pre_1_0_release_notes.md) are
complete. This checkpoint records release readiness work, not a published
version. Unsupported capabilities and their acceptance gates are tracked
separately in the [future roadmap](future_roadmap.md).

## Explicit limits retained

No general manifold/sheaf engine, universal quantization, interacting continuum
QFT, analytic domain proofs, arbitrary braided category solver or infinite tensor
analysis. Finite capability implementations must not silently imply these features.

Phase-5 scope limits: finite complex orthonormal realizations; nonempty finite sums;
exact projector checks with supplied bases; finite trivialized bundle products.
Weighted-section coherent duality, continuous external products, and nontrivial
bundle transitions remain unsupported. Existing weighted section operations remain
available through their separate explicit measure-aware realization.

Phase-6 scope limits: finite occupation bases and all-vector domains only; bosonic
total-particle cutoffs are explicit. Γ uses numeric determinant/permanent blocks
(the permanent path rejects more than 20 particles); no unbounded lift or full
infinite bosonic tensor equivalence is claimed. Arbitrary symbolic CAR rewriting,
mixed-statistics embeddings and general odd graded tensor maps remain deferred.
Occupation provenance is retained in object/occurrence/support keys so unknown
morphisms cannot bypass the parity guard by dropping realization metadata.

Phase-7 limits: no automatic variable-fiber transport, symbolic positivity theorem,
generic Fréchet calculus, unbounded trace or infinite Fock lift. Finite SW proofs
use exact scalar simplification; no new approximate-residual acceptance rule is
introduced. Specialized legacy ladder/transition solvers are deliberately guarded.

Phase-8 limits: finite states and ordinary finite lattices; fixed-basis transport
with supplied verified inverses; positive-definite finite real test spans without
field dynamics or a continuum representation; free-renaming algebra inclusions;
rational polynomial rings and positive-rank finite free modules. Scalar restriction
does not infer finite freeness. Coordinate charts do not imply a scheme/sheaf engine.
See the [extension guide](../src/theory_extensions.md) and [future roadmap](future_roadmap.md).
