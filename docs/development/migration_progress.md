# Backend migration progress

Updated 2026-12-09. This is the working checklist for the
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

## Next implementation handoff

Phase 9 is next: audit compatibility, public APIs and documentation links; remove
transitional duplication only where the shared protocol preserves behavior;
compare performance; document saved-expression limits and pre-1.0 release changes.
Preserve the package UUID, aligned notebook helper, explicit representation/rule
boundaries and fixed-fiber/parity guards. Rerun all supported examples and tests.

## Remaining checkpoints

- [ ] Phase 9: compatibility and API/link audit, transitional cleanup, performance
  comparisons, refreshed examples/notebook and pre-1.0 release notes.

Unsupported capabilities now have a dedicated [future roadmap](future_roadmap.md),
including prerequisites, acceptance gates and supported alternatives. They are
separate from the remaining work needed to complete this backend migration.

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
