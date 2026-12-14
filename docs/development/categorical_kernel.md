# Phase 0–2 categorical kernel implementation

Implemented 2026-12-09. This records the initial executable kernel, not completion
of the [full migration](bundle_backend_migration.md).

## Baseline and dependency audit

Before changing runtime code, the direct Julia runner passed 1,015 assertions in
38 testsets. The existing 51-cell notebook and five standalone examples were the
previously verified application baseline. This implementation adds new tests and a
sixth script; final run counts are recorded in implementation status.

The audit identified these integration boundaries:

| Boundary | Decision in this milestone |
| --- | --- |
| `QExpr.sig::Signature` | Widen to `Union{Signature,MorphismSignature}`; retain one public AST |
| Legacy boundary flattening/sorting | Preserve it for space signatures; abstract signatures have explicit domain/codomain |
| Legacy independent-support commutation | Never run those rules on abstract morphisms |
| Cheap constructor normalization | Typed constructors enforce their own supported laws; no legacy algebra lookup |
| `scope` and structural sorting | Abstract scopes report typed objects; keys include context UUID and object keys, not printed names |
| Numeric coefficients | Preserve central Symbolics coefficients; reject non-scalar substitutions into scalar slots |
| Native rewrite callbacks | Add an explicitly trusted, scoped adapter with replacement validation |
| `TermInterface` and substitution | Reconstruct through typed operations, including tensor; preserve endpoints and context |
| Display/scalar views | Add typed-arrow rendering; do not treat abstract objects as Hilbert-space supports |
| Advanced analytic operations | Preserve old path; explicitly reject unsupported abstract operations rather than access `.sig.left` |

## Concrete typing and identity decisions

`MapContext` declares the supported built-in linear/dagger/strict-monoidal law sets.
The flags are explicit trusted declarations of these fixed contracts, not an arbitrary
category-proof or capability-inference engine. A plain context supports composition
and identities, without addition or adjoint. No symmetry or trace is implied.
`MapObject` has fresh declaration identity and is not an `AbstractSpace` subtype.
Derived ordered tensor objects have structural keys and retain repeated factor slots.

`MorphismSignature` contains domain and codomain MapObjects, which carry context
identity. It therefore participates in QExpr equality/hash without a mutable side
table or invented Hilbert space. Legacy space signatures and scalar behavior remain
unchanged. Both paths use the same QAtomic/QExpr nodes and validated public operations.

Abstract terms live in their free carrier context. `with_relations` creates an
immutable presentation refinement sharing that carrier's generator declarations.
The selected quotient relations live in the explicitly supplied strategy or
representation, not as globally installed properties of the carrier. Normalized
results must be interpreted under the strategy's selected assumptions; they do not
retroactively change the source terms. This permits two orientations/refinements
without mutable context or cross-call rule leakage.

A representation stores its exact presentation. Composition of representations and
homomorphisms checks those presentation identities, not only shared carrier names.
Nonfaithful images are permitted, but their extra identities never propagate back
to the source presentation. Matrices are frozen on input and copied on output.

## Implementation ownership and loading

- `src/structure/types.jl`: pure context, object and signature descriptors; loads
  before QExpr and has no expression dependency.
- `src/structure/morphisms.jl`: typed QExpr factories, composition, linear operations,
  dagger/tensor, substitution, scope and rendering.
- `src/structure/presentations.jl`: relation/presentation records, strategy provenance,
  ordered polynomial work storage and bounded normalization.
- `src/representations/finite/matrix_representation.jl` and `src/structure/homomorphisms.jl`: checked finite matrix representations, algebra
  homomorphisms, and their supported composition.

Expression-level files load after QExpr; names of later generic operations appear
only in function bodies evaluated after module loading. Public exports remain
centralized in `src/SymbolicQuantumTheory.jl`. The integration branches in existing
operations distinguish the two signature types before accessing their fields.

## Executable checks

The new tests exercise typed composition and rejection, parallel addition including
zero maps, contextual identity/hash isolation, substitution, display, TermInterface,
strict tensor unit/associativity/interchange, dagger reversal, and missing capabilities.
They check generic free words, the two orientations of a canonical equation, cyclic
and growing strategies, budgets, trusted native callbacks and undeclared generators.

A complete finite Pauli presentation is verified independently against matrices.
Tests check preservation of unit, linear combinations, multiplication and involution,
all defining relations, immutable images, invalid representations, homomorphism
composition and nonfaithful representations. Existing tests remain the check that
introducing a second signature type does not alter represented quantum calculations.

See the [public guide](../src/typed_algebras.md) and
[runnable example](../../examples/typed_maps_and_geometry.ipynb). The notebook introduces the
new kernel before its existing spin example and retains the aligned result helper.

## Limits and next checkpoint

The kernel supports single-carrier algebra presentations and their finite matrix
representations. General arrows may have multiple objects, but multi-object algebra
presentations and arbitrary representation targets are not implemented. Strict
ordered monoidal coherence is a normalization convention; no general coherence
prover, braid, fermionic category, compact closure, or analytic trace is supplied.

Rewrite normalization is budgeted and strategy-dependent, not an ideal-completion
or universal equality decision procedure. Trusted callbacks remain assumptions.
The explicit matrix tolerance options check numeric relations to that tolerance;
they do not certify exact algebraic equalities.

The subsequent phases 3–4 checkpoint now supplies geometric/analytic construction
records, finite section maps, and representation-backed HilbertSpace/ContinuousSpace
adapters. See [geometric models](../src/geometric_models.md). The underlying model
holds a MapObject; the legacy space adapter continues to supply the quantum support
signature, so existing operations remain available. The finite composite checkpoint now supplies occurrences, sums/tensors,
coherent maps, duality, sectors and partial trace; see
[composite models](../src/composite_models.md). The finite phase-6 Fock/statistics checkpoint is documented in
[Fock models](../src/fock_models.md). Remaining work is tracked in
[migration progress](migration_progress.md). Fixed-object formal calculus and finite solver migration are now covered by
[typed calculus](../src/typed_calculus.md). Analytic domain proofs and automatic
transport remain unsupported.
