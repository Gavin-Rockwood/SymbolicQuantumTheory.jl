# Project guide

This package uses one Julia module with explicit includes and exports. Start with
[`src/SymbolicQuantumTheory.jl`](../../src/SymbolicQuantumTheory.jl) to see
load order and the public API. Each feature has an entry file named after its
folder; those files explicitly include their implementation files.

See the [2026-12-10 reorganization plan](reorganization_plan.md) for the original
ownership targets, basis rewrite policy, and staged migration gates. The source
map below describes the current tree.

## Source ownership

| Folder | Responsibility | Suggested starting point |
| --- | --- | --- |
| `src/algebra/` | Algebra declarations, generator construction, native rules, normalization, and simplification | [`types.jl`](../../src/algebra/types.jl), then [`algebra.jl`](../../src/algebra/algebra.jl) |
| `src/structure/` | Typed-map kernel, abstract algebra presentations, homomorphisms and scoped strategies | [`types.jl`](../../src/structure/types.jl), then [`presentations.jl`](../../src/structure/presentations.jl) |
| `src/spaces/` | Primitive spaces, bundles and fibers, composite spaces, identity, and input/output signatures | [`spaces.jl`](../../src/spaces/spaces.jl) |
| `src/geometry/` | Bases, measures, bundles, abstract model declarations, rational affine/module geometry and local smooth charts | [`models.jl`](../../src/geometry/models.jl), [`affine.jl`](../../src/geometry/affine/affine.jl), [`smooth.jl`](../../src/geometry/smooth/smooth.jl) |
| `src/qexpression/` | Shared expression representation, operator constructors, binary composition, arithmetic, scalar bridge, `QuantumDisplay` context, display, and TermInterface | [`QExpr.jl`](../../src/qexpression/QExpr.jl), then [`qexpression.jl`](../../src/qexpression/qexpression.jl) |
| `src/states/` | Eigenfamily declarations, shared ket construction, normalization, overlaps, contractions, and eigenstate action | [`constructors.jl`](../../src/states/constructors.jl), then [`states.jl`](../../src/states/states.jl) |
| `src/families/` | Built-in algebra declarations, state factories and rules, notation, and family-specific physics | [`families.jl`](../../src/families/families.jl), then the family-local entry point, including [oscillator](../../src/families/oscillator/family.jl), [configuration](../../src/families/configuration/family.jl), and the [canonical facade](../../src/families/canonical/family.jl) |
| `src/indices/` | Bound-index identities, measure-aware delta dispatch, formal accumulations, finite expansion, and binder hygiene | [`indices.jl`](../../src/indices/indices.jl) |
| `src/functions/` | Package-owned symbolic scalar function constructors and their Symbolics derivative, rebuild, and display rules | [`functions.jl`](../../src/functions/functions.jl) |
| `src/operations/` | Operator functions, basis rewriting, traces, expectations, substitution, and specialized occupation word algebra | [`operations.jl`](../../src/operations/operations.jl) |
| `src/representations/` | Explicit finite matrix, Fock and section realizations, including local smooth sections, plus model adapters | [`representations.jl`](../../src/representations/representations.jl) |
| `src/series/` | Local power series, coefficient rules and general conjugation expansions | [`series.jl`](../../src/series/series.jl) |
| `src/calculus/` | Fixed typing, ordered differentiation, harmonic scalar algebra and unitary frames | [`calculus.jl`](../../src/calculus/calculus.jl) |
| `src/perturbation/` | Block decomposition, SW driver and static, occupation, mixed and harmonic generator solvers | [`perturbation.jl`](../../src/perturbation/perturbation.jl) |

The algebra declaration files load before spaces, since spaces store an `Algebra`.
The rewrite engine loads after `QExpr`. Indices and symbolic functions load
before the generic state interfaces and families. Shared expressions and model
interfaces load before concrete representations. Series and calculus load before
the SW solvers; a few explicit adapters load after both interfaces exist. In
particular, finite blocks extend the block protocol and finite storage extends
series dependency checks. The typed tensor interface declares its exchange guard
early; the Fock representation implements it. Scalar display hooks load last
so all function heads exist. Runtime forward references across these boundaries
are intentional. Do not replace explicit include lists with file discovery.

## State construction

Both public `ket` methods call the internal `build_ket` function in
[`states/constructors.jl`](../../src/states/constructors.jl):

```text
ket(name, space)                     fresh declaration identity
ket(family, labels...)               validated labels and structural identity
          │
          └── build_ket(...)         shared normalization metadata and signature
                    └── QExpr
```

Named states remain distinct even when their names match. A family member is
identified by its family, labels, and degeneracy. Family validators run before
construction, including when substitution reconstructs a family member.
`StateNotation` on each `EigenFamily` controls only the outside qualifier; the
display layer shares this metadata across kets, bras, and formal overlaps.
`build_ket` rejects unit normalization for delta-normalized states and records the
same normalization fields for both atomic state kinds. It does not introduce a
second state-expression type.

`fock_state`, `position_state`, `momentum_state`, and `coherent_state` delegate to
the family-based `ket` method. Both `bra(name, space)` and
`bra(family, labels...)` take the adjoint of their corresponding `ket` call.

## Review and validation

Tests mirror source features under `test/algebra`, `test/spaces`,
`test/qexpression`, `test/states`, `test/families`, `test/indices`, `test/functions`, and `test/operations`.
[`test/runtests.jl`](../../test/runtests.jl) lists all active test files explicitly.
Some tests intentionally cover a feature boundary, such as space signatures and
composition, or overlaps and scalar payloads.

Run the suite from the project root:

```sh
julia --project=. test/runtests.jl
```

The [example notebook index](../../examples/README.md) gives independent entry
points for worked calculations and instructions for running them.
User-facing contracts live in [semantics](../src/semantics.md) and the
[symbolic functions guide](../src/symbolic_functions.md); implementation
history and verified scope live in [implementation status](implementation.md).
The [family extension guide](../src/family_extensions.md) explains the dependency
boundary, hooks, and family-local tests.

Use lowercase folder names and ordinary function/factory names. Capitalized names
usually identify types and their same-named constructors, with exceptions such as
the familiar symbolic `DiracDelta` and `KroneckerDelta` heads. Type-specific filenames may use
the type's name; use `types.jl` where that would collide with the feature entry
file on a case-insensitive filesystem. Add public exports deliberately to the
package entry point. Preserve binary product grouping and validated signatures
when moving or extending code.

Explicit ordered polynomial expansion (`expand`) lives in `src/algebra/expansion.jl`. It uses
temporary associative words to apply adjacent-product rules and returns ordinary
`QExpr` objects. `src/operations/commutators.jl` builds commutators on that public
expander. This opt-in operation may reassociate products; ordinary constructors
and displays continue to preserve unrelated binary grouping. Regression tests
live in the matching algebra and operations test directories.

Power-series expansion lives in `src/series/`: context/dependency and extension
validation, private coefficient arithmetic, scalar/operator rules, conjugation,
and the public `power_series` traversal. `src/series/rules/derivative_fallback.jl` owns
the internal scalar derivative fallback and ordered polynomial quantum derivative.
Tests are explicitly included from `test/series/power_series.jl`. Start with the
local power-series section of `docs/src/semantics.md` for contracts and extensions.

Static Schrieffer–Wolff analysis lives in `src/perturbation/`: block projections,
generator-solver contracts and eigenoperator solving, followed by the recursive
SW driver and observable transformation. It reuses `src/series/` and returns
ordinary expressions. Tests live in `test/perturbation/`; public contracts and
extension examples are in [the SW guide](../src/schrieffer_wolff.md).

Number-operator functions and their single-mode ordered normalization live in
`src/operations/occupation/functions.jl`; `expand` dispatches
there only when an explicit occupation function occurs. The occupation-dependent
SW solver and its domain conditions live in `src/perturbation/solvers/occupation.jl`.
Tests mirror these files in `test/operations/` and `test/perturbation/`.

Multimode occupation binding and vector-shift normalization extend the single-mode
code in `src/operations/occupation/multimode.jl`. The shared OccupationSolver
handles scalar or tuple occupations. `src/calculus/` owns public differentiation,
finite harmonic scalar arithmetic and unitary frames without depending on SW.
`src/perturbation/solvers/` implements `solve_time_generator`, which the SW
recursion calls when `time` is supplied. Tests include independent
matrix/time-derivative checks as well as comparisons of exponential and polynomial
representations of the same unitary frame.

`src/operations/occupation/transition_algebra.jl` provides sparse bosonic-shift/Pauli matrix-unit
arithmetic and reconstructs ordinary expressions in a Pauli basis.
`src/perturbation/solvers/transitions.jl` owns transition descriptors, explicit retained
sector selection, mixed diagonal-energy solvers, and their harmonic extension.
The existing BlockDecomposition and SW recursion remain the common driver; block
normalization respects a harmonic selector’s time coordinate. Tests cover exact
retained resonances, full-elimination failures, independent matrix checks and
three-mode coupler-mediated exchange.

## Planned categorical and algebraic backend

The [categorical and algebraic backend migration plan](bundle_backend_migration.md)
specifies the proposed typed object/morphism foundation, explicit capabilities,
abstract algebra presentations, rewrite strategies, representations, geometric
constructions, compatibility phases, and acceptance gates. Bundles provide geometric
structure where relevant; abstract algebra objects do not require a bundle or Hilbert
realization. The existing filename is retained for stable links. The initial
phase 0–2 kernel is now implemented; the remaining proposed APIs are
not yet available. See the [kernel implementation record](categorical_kernel.md)
and [public typed-algebra guide](../src/typed_algebras.md).

## Geometry and single-space bridge (2026-12-09)

Phases 3–4 now have an initial implementation in `src/geometry`: explicit bases,
vector fibers, bundle maps, measures, section/Hilbert models, executable finite
sections and weighted kernel maps. Hilbert/continuous spaces hold explicit
representations; checked operator realizations connect abstract presentations to
existing Pauli calculations. Continuous completion and Schwartz domains remain
declarations. See `docs/src/geometric_models.md` for contracts and limitations.

Local smooth overlaps live in `src/geometry/smooth/`, and scalar section,
ordered differential and oscillator bridge actions in
`src/representations/sections/`. Explicit `rewrite` selection and
same-signature generator changes live in `src/operations/`. The oscillator
and configuration families have separate hooks, with the legacy canonical
facade retaining its combined convention. See the
[public guide](../src/coordinate_transformations.md) and
[transformation plan](transformation_rewrite_plan.md). Hydrogen is a
validation example, not a special case in geometry.

## Finite composite checkpoint (2026-12-09)

Phase 5 adds model occurrences, finite direct sums/tensors, explicit symmetry,
coherent maps and finite duality, embeddings, projector-backed sectors and typed
partial trace. Legacy signatures expose an ordinary symmetric context; composite
model adapters preserve their existing order convention. Bundle fiberwise/external
products remain distinct from state-space tensors. See
[contracts and limits](../src/composite_models.md) and the maintained
[remaining-work checklist](migration_progress.md). Fock/statistics is phase 6.

## Finite Fock/statistics checkpoint (2026-12-09)

Phase 6 adds explicit finite occupation models, CAR/CCR-boundary checks, parity-safe
embeddings, signed exchange, finite Γ/dΓ lifts, and direct-sum factorization maps.
The phase-braid test prevents an involutive-swap assumption. Legacy and typed
exchange paths are guarded against silently applying ordinary rules to fermions.
See [contracts and exchange audit](../src/fock_models.md) and
[remaining work](migration_progress.md). General symbolic graded rewrites and
unbounded lifts remain unsupported; phase 7 is the next migration checkpoint.

## Supported calculus/solver checkpoint (2026-12-09)

Phase 7 reuses series, derivatives, frame and SW drivers with typed objects and
explicit finite realizations. Matrix-unit expressions expose scalar parameters to
substitution/calculus. Finite state, density, occupation and block constructors
supply checked capabilities. Variable-fiber calculus and unsafe legacy solver
mixing are rejected. See [typed calculus](../src/typed_calculus.md) and
[migration progress](migration_progress.md). Phase 8 now adds optional theory records,
finite states/lattices, explicit transport, declared fields/locality, and rational
polynomial/module adapters. See the [extension guide](../src/theory_extensions.md)
and [future roadmap](future_roadmap.md). Phase 9 is verified in [migration progress](migration_progress.md).

Local simplification is separate: `src/algebra/simplify.jl` owns the bounded
fixed-point traversal used by both backends, and
`src/structure/simplification.jl` supplies typed local structural/relation rules.
Neither simplifier delegates to polynomial expansion.
