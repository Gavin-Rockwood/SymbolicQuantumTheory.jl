# Future capabilities roadmap

Updated 2026-12-10. This tracks unsupported capabilities separately from the
[completed backend migration](migration_progress.md). It is not a promise that
every proposed theory admits one ordinary bundle realization. Compatibility,
local performance results, and saved-expression limits are tracked in the
[pre-1.0 release notes](pre_1_0_release_notes.md).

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
| Derive expectations, overlaps, or state representations from arbitrary family relations | Explicit state/representation data, algebra or domain assumptions, and independent comparisons with concrete models | Families declare the formulas or realizations they support through [shared hooks](../src/family_extensions.md). Undeclared state calculations remain formal. |

The occupation-function solvers still reject labeled fields, quadratures without
explicit ladder conversion, unknown generic operators and custom rewrite rules
inside that specialized normal form. Automatic resonant-block inference,
perturbative convergence/error bounds and general time-varying unperturbed
Hamiltonians remain future work. Use explicit retained transitions and the
supported finite or ladder capabilities; a symbolic nonzero denominator is not
an error estimate. Device-calibration integration and validated units/dynamics
comparisons remain in the linked application roadmap.

Symbolics 7.46.0 with SymbolicUtils 4.51.0 can lose an exact multiplicative
coefficient when constructing a difference of squared radicals. With real symbolic `x,y`,
`(2sqrt(2x*y))^2 - sqrt(8x*y)^2` reproduces this in Symbolics alone. Keep
square-root comparisons unsquared and normalize the exact radicals before
testing whether their difference vanishes.

## Geometry and analysis

The [coordinate assignment workflow](../src/coordinate_transformations.md)
generates local differential-operator substitutions directly, without a
section model or measure. The hydrogen example rewrites a specified
Hamiltonian and computes the metric and density when using them. The
separate local chart API still supports measured sections. Neither API
automatically builds a global atlas or quantizes a classical model.
The [coordinate plan](target_space_coordinates_plan.md)
and [transformation plan](transformation_rewrite_plan.md) track the contract
and deferred extensions.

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

### Deferred classical fields and quantization

Classical Lagrangian mechanics and field theory are a separate extension.
Start with a configuration bundle $E\to X$ over time or spacetime, where
classical configurations are sections and their first jets record first
derivatives. A first-order Lagrangian is a density on the first jet bundle.
Its action and variation need explicit integration, admissible variations
and boundary conditions, with acceptance against known Euler–Lagrange
equations and boundary terms. Target field redefinitions cover the identity
on $X$ and act on jets by prolongation. Changes of spacetime coordinates
act on the base as well and are a different operation.

After first-order variation works, add a regular Legendre transform under
an explicit regularity condition and verify equivalence to the corresponding
Hamiltonian equations on a reference model. Singular Legendre transforms,
constraints and gauge reduction are later work. Any bridge from classical
field theory to QFT must specify the quantization prescription, observables
or relations, representation and domain assumptions for a chosen model.
Neither the bundle geometry nor the Legendre transform automatically
supplies a quantum field theory.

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
