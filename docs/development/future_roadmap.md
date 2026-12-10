# Future capabilities roadmap

Updated 2026-12-09. This tracks unsupported capabilities separately from the
[backend migration checklist](migration_progress.md). Phase 8 implements finite
extension examples; phase 9 still closes the foundational switch. This list is
not a promise that every proposed theory admits one ordinary bundle realization.

## Next: finish the migration (phase 9)

Audit compatibility and public exports, remove transitional duplication only
where adapters preserve behavior, check documentation links and saved-expression
expectations, compare representative performance against the previous backend,
and write pre-1.0 release notes. Rerun the full tests, examples, and notebook.
Include rational-frame expressions in the performance comparisons: large free
polynomial expansion can be expensive; explicitly selected finite reduction is
the supported alternative for those examples.
Acceptance: documented supported paths retain their meaning, abstract rules do
not leak from representations, and regressions are explained or resolved.

## Near-term extensions with bounded contracts

| Capability currently unsupported | Dependency and acceptance gate | Current supported path |
| --- | --- | --- |
| General inverses and noncommuting Fréchet derivatives of exponentials | Explicit inverse witnesses and ordered integral/derivative semantics; verify noncommuting matrix examples | Checked finite frame inverses; existing fixed-object formal series rules |
| Symbolic positivity and approximate SW residual certification | Separate exact proof and tolerance contracts; reject invalid certificates | Explicit finite numerical density checks; exact simplified finite SW equations |
| Weighted-section coherent duality and real scalar extension | Measure-aware pairing/dual contracts and scalar-field compatibility tests | Explicit weighted-section realization; complex orthonormal composite models |
| Symbolic CAR normal ordering, mixed-statistics embeddings, general odd graded maps | Parity-preserving graded composition and sign/coherence tests | Finite occupation bases with explicit parity guards |
| Multi-object algebra presentations and representations | Parallel-arrow relations and checked multi-carrier representation semantics | General typed arrows exist; algebra presentations use one carrier with central scalars |
| Superoperators, channels and open-system generators | Explicit operator-space typing, complete positivity/trace contracts and finite reference checks | Ordinary operator maps and finite density-state calculations |
| General algebra inclusions and locality on quotient presentations | Injectivity witnesses distinct from relation preservation; diagram and locality compatibility tests | Free-generator renaming inclusions; separately declared ordinary locality |
| More ring/module capabilities | Localizations, quotients, zero/general/projective modules and noncommutative coefficients each need distinct contracts | Rational polynomials, positive finite free ranks, semilinear maps, explicit restriction/base change |
| Richer application solvers and device models | Capability-based specialization, unit conventions, reference benchmarks | Existing guarded ladder solvers and finite model drivers; [QuantumDevices analysis](quantumdevices_analysis.md) tracks application gaps |

The occupation-function solvers still reject labeled fields, quadratures without
explicit ladder conversion, unknown generic operators and custom rewrite rules
inside that specialized normal form. Automatic resonant-block inference,
perturbative convergence/error bounds and general time-varying unperturbed
Hamiltonians remain future work. Use explicit retained transitions and the
supported finite or ladder capabilities; a symbolic nonzero denominator is not
an error estimate. Device-calibration integration and validated units/dynamics
comparisons remain in the linked application roadmap.

## Geometry and analysis

Nontrivial bundles need transition maps, cocycle checks, compatible local sections,
and gluing before they can support actual global calculations. General manifolds,
sheaves, schemes, numerical PDEs, connections, curvature, gauge reduction, BRST,
and parameter-dependent rank changes remain unsupported. The finite transport
example checks chosen invertible maps between fixed bases; it does not construct
a connection or identify unrelated fibers automatically. Acceptance for a future
connection layer includes chart compatibility and covariant-derivative identities.

Continuous L² completion, unbounded operator domains, self-adjoint extension
proofs, unbounded traces, direct-integral analysis, infinite tensor products and
continuous external bundle products need analytic contracts and independent
verification. Formal completion/domain declarations are not proofs. Finite direct
sums currently require nonempty summands and verified bases/projectors; zero-dimensional
state objects and infinite sums remain deferred.

## Fock spaces, fields, and local quantum theory

Unbounded second quantization, full infinite bosonic tensor equivalence and
scalable permanent algorithms remain deferred. Current bosonic models have an
explicit total-particle cutoff; the numerical permanent path rejects more than
20 particles. Infinite models need controlled domain and convergence tests.

The smeared-field example is a finite real test span with a positive-definite
pairing. Degenerate pairings require a null-space quotient. Continuum test spaces,
free-field dynamics, vacuum/GNS constructions, non-Fock representations,
interacting continuum QFT, renormalization and causal local nets remain future
work. A declared CCR or locality relation does not supply any of these structures.
Acceptance should start with a specified free theory, two-point function,
representation/domain contract, and independently checked locality and dynamics.

## Broader categorical and geometric ambitions

General braided/anyon calculations need explicit braiding and coherence evidence;
the current non-symmetric typing guards do not provide a braid solver. Automated
relation completion, general theorem proving, derived/higher categories and a
scheme/sheaf engine require separate projects and testable milestones.

Universal automatic quantization, a faithful encoding of all quantum theories in
ordinary bundles, and quantum gravity are not implemented or promised. Add each
new theory through explicit structures, maps, assumptions and realizations, with
an executable example demonstrating the claimed capability before broadening the
public contract.
