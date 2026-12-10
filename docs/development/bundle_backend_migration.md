# Categorical and algebraic backend migration plan

Status: phased migration plan, 2026-12-09. The initial phase 0–2 kernel is
implemented; see [implementation decisions and limits](categorical_kernel.md).
The initial finite geometry and single-space bridge (phases 3–4) is also implemented;
see [geometric models](../src/geometric_models.md). The finite phase-5 implementation is described in
[composite models](../src/composite_models.md); the finite phase-6 checkpoint is documented in
[Fock models](../src/fock_models.md). The supported phase-7 calculus/solver checkpoint is described in
[typed calculus](../src/typed_calculus.md). Phases 8–9 remain planned.
Proposed general capabilities below are not all available.
Revision: incorporates the agreed typed-morphism foundation, ordered composition
by default, explicit algebra presentations and representations, and extensible
categorical/geometric structure. This supersedes the earlier requirement that
every object have a geometric bundle root. The filename is retained for stable links.

This document specifies the full switch. The implementation record and public
typed-algebra guide distinguish the delivered kernel from later proposed APIs.

## 1. Objective and architectural contract

Make typed objects, morphisms, and explicit structure the common foundation of
SymbolicQuantumTheory.jl. Bundles, derived spaces, and abstract algebras participate
in this framework; none is required to masquerade as another. Retain `QExpr` as the
shared public quantum/algebraic expression AST, adapting its typing where needed.

The architecture is a graph of declared structures and constructions:

```text
Typed objects and morphisms: identities, source/target, composition
                              |
        Explicit capabilities and their laws/conditions
        linear, monoidal, dagger, dualizable, graded, braided, analytic
                              |
       +----------------------+----------------------+
       |                      |                      |
Geometry and bundles    Algebra presentations    Modules and spaces
bases, fibers, maps     generators + relations   sections, tensor, dual,
analytic structures    abstract expressions      sectors, optional Fock
       |                      |                      |
       +-------- explicit constructions and representations --------+
                              |
           QExpr with typed, context-scoped expressions
                              |
           states, observables, locality, and dynamics
                              |
             existing analytic operations and solvers
```

This is a conceptual dependency graph, not a requirement that every application
instantiate every layer. An abstract algebra calculation can start without a
bundle or Hilbert representation; a geometric map need not be a quantum operator.
A theory record links the relevant structures, representations, and dynamics.

The default for composable operator generators is **ordered composition with no
assumed commutation relation**. It neither asserts that a commutator is nonzero nor
permits a swap without justification. Additional equalities come from the selected
category's structural laws, an algebra presentation, an explicit tensor structure,
or a representation. Normalization strategies choose how to use those equalities.

### Non-negotiable invariants

1. Every supported object and morphism has immutable construction/typing data and
   an explicit context. A geometric origin is required only when its construction
   claims one. Convenience constructors use the same validated protocols.
2. Composition validates source/target and context compatibility. Operators are
   linear morphisms in supported linear contexts; not all geometric morphisms are
   linear, additive, invertible, or equipped with an adjoint.
3. Capabilities carry laws, scope and assumptions. Monoidal, symmetric, braided,
   graded, dagger and dualizable structures are separate declarations, not universal
   booleans that enable arbitrary operations without coherence requirements.
4. Algebra generators and relations exist before representation. A representation
   preserves the declared algebraic structure; it can have a kernel and need not
   reflect equalities back to the abstract algebra.
5. No commutation rule follows from different names or disjoint geometric labels.
   Independent-factor identities require explicit tensor embeddings and structure.
6. Geometry keeps explicit roles: configuration, spacetime, slice, parameters, time,
   point; classical field values, amplitudes and quantum state fibers remain distinct.
7. Sections are not automatically Hilbert spaces. Regularity, measures, pairings,
   quotients, completion, and unbounded-operator domains are supplied or unresolved.
8. Fock construction and quantization choices are optional. Neither geometry nor
   categorical syntax selects a vacuum or a quantum representation automatically.
9. Declaration identity, structural equality, equality modulo relations, and
   equivalence/isomorphism are distinct. Maps witness identifications where needed.
10. Declared, checked and unresolved facts remain distinguishable. Expression
    construction does not solve arbitrary word problems, prove category axioms,
    perform integration, or quantize automatically.
11. Preserve existing scalar semantics, noncommuting order, scoped rules, binder
    hygiene, directed overlaps and display within their existing declared contexts.
12. Retain one public quantum/algebraic expression language. Lower-level immutable
    descriptor records are allowed; a second incompatible operator AST is not.

## 2. What the current backend actually does

The last verified baseline is 1,015 assertions in 38 testsets, five standalone
examples, and 51 executed notebook code cells with 56 checked math outputs.
These counts record the previous verification; this planning change does not
rerun the suite or alter runtime behavior.

| Current location | Current behavior | Required change |
| --- | --- | --- |
| `src/spaces/primitive.jl` | Independent `HilbertSpace` and `ContinuousSpace` declarations hold UUIDs and algebras | Route declarations through typed objects, optional geometric constructions, and explicit representations |
| `src/spaces/bundles.jl` | A bundle stores a base, optional dimension, and one algebra; `fiber` performs limited label checks | Separate base, fiber model, bundle structure, representation, and validation |
| `src/spaces/composite.jl` | Thin tensor/section/Fock/sector wrappers | Validated construction records with analytic/statistical requirements |
| `src/spaces/properties.jl` | `spacekey` drives equality/hash; several spaces inherit bundle algebra; bosonic Fock chooses boson algebra | Central identity protocol, explicit representation lookup, richer dimension queries |
| `src/spaces/signatures.jl` | Unordered unique space boundaries, sorted by structural keys | Distinguish space models from subsystem occurrences; preserve current ungraded behavior |
| `src/qexpression/composition.jl` | Matching boundaries determines contraction/composition versus independent products | Use migrated supports and validate any explicit transport/embedding |
| `src/algebra/generators.jl` | Generator identity includes `spacekey`, name, and mode label | Separate abstract presentation generators from their represented generators and supports |
| `src/states/EigenFamily.jl`, `constructors.jl` | State families and atoms refer directly to spaces | Preserve state identity while validating new represented-space capabilities |
| `src/indices/` | Separate formal counting/continuous measures, indices and deltas | Connect bound domains to geometry without confusing symbolic measures with analytic certificates |
| `src/algebra/normal_forms.jl` and occupation/mixed normalizers | Independent supports may be reordered | Require declared tensor structure for exchange; reject unsupported graded/braided paths |
| `src/series/`, `src/perturbation/` | Depend on signatures, supports, generator structure and ambient embedding | Adapt through protocols; keep mathematical algorithms wherever possible |
| `src/qexpression/` display files | Inspect concrete space types and fields | Render through stable queries, retaining current notation by default |

Existing `SectionSpace(B)` has no regularity/measure/completion specification.
`FockSpace` currently accepts a statistics symbol without providing general CAR
semantics. A `SectorSpace` label alone does not establish a projector or inclusion.
These are migration issues to resolve explicitly, not merely fields to rename.

## 3. Mathematical distinctions the backend must encode

### 3.0 Categorical, algebraic, and geometric structures

The common kernel provides objects, typed morphisms, identities, and associative
composition. Specific contexts add structure on hom-sets, tensor products, dagger,
traces, or duals. A category of base spaces need not have linear hom-sets; an algebra
can be described as a one-object category enriched over the chosen scalar modules,
with composition giving multiplication. Its single abstract object is not an
invented Hilbert space.

Category-theoretic, differential-geometric and algebraic-geometric features must
have distinct contracts. Bundle and connection support does not implement algebraic
geometry. Ring/module objects, sheaves and schemes are extension targets with
separate stages of support; the switch includes a minimal ring/module validation
example, not a general scheme or sheaf-cohomology engine. Keep a scalar-ring
protocol, typed base-change maps, and variance information available so extensions
can be meaningful rather than name-only wrappers.

Maps of affine geometric models and their coordinate-ring maps have opposite
variance. An algebraic-geometry adapter must state the direction of each map rather
than reuse an unqualified covariant composition helper. The initial example tests
that direction on a supported polynomial substitution; it does not claim that all
bases have coordinate rings or that all quantum algebras are commutative rings.


### 3.1 Four uses of bundles

| Role | Example | Meaning of a section/fiber |
| --- | --- | --- |
| Classical configuration/field bundle | E over spacetime X | A section is a classical field configuration |
| Wavefunction bundle | Complex vector bundle W over configuration Q | Suitable square-integrable sections can represent quantum states |
| Local state bundle | A family of local Hilbert spaces over lattice sites | Fibers describe local quantum state spaces; their many-site tensor product is a separate construction |
| Representation/state-family bundle | Hilbert fibers over parameter space P or time T | Fibers are quantum representations at different parameter/time values; comparison requires specified identifications or transport |

Time and parameter dependence in a local trivialization must not silently assert
that a global trivialization exists. Adding vectors in different fibers requires
an identification or a map. Existing fixed-space, parameter-dependent expressions
remain valid in their explicitly fixed representation.

### 3.2 Sections, local products, and Fock spaces

Use finite examples to enforce the distinction before generalizing to continua:

- Complex line fibers over L discrete sites, with counting measure, give a
  one-particle section Hilbert space of dimension L.
- Two-dimensional local state fibers over L sites give an L-site spin state
  space of dimension 2^L via a tensor product. Their section space would instead
  have dimension 2L with the same finite counting construction.
- Bosonic Fock space over the L-dimensional one-particle space has variable
  particle number and is infinite-dimensional for L > 0.
- Fermionic Fock space over it has dimension 2^L, but is not identified with the
  spin tensor product just because dimensions coincide. Any correspondence must
  specify ordering and operator/sign conventions.

Distinguish fiberwise tensor products over the same base from external products
over a product base and completed Hilbert tensor products of state spaces.
Do not equate sections of a fiberwise tensor bundle with the Hilbert tensor product
of its section spaces. Likewise, a direct integral of Hilbert fibers is not a
continuous tensor product of local Hilbert spaces.

The distinction between fiberwise and external constructions is standard; the
[fiberwise tensor-bundle definition](https://ncatlab.org/nlab/show/tensor%2Bproduct%2Bof%2Bvector%2Bbundles)
uses a common base and tensors the fibers at each point. Our API must expose
which construction is requested rather than overload one ambiguous operation.

### 3.3 Mechanics as the time-only case

For a particle with configuration manifold Q, histories are sections of a
configuration bundle over time, such as the trivial bundle T × Q over T.
A Schrödinger representation can separately use a wavefunction bundle over Q and
an L2 construction with a specified measure. These two bases serve different roles.

Thus a particle moving in three spatial dimensions can be described by three
coordinate fields over time: the 0+1D interpretation counts the base dimensions
of that history description, not the dimension of Q. This perspective is described
in the [McGill 0+1D field-theory notes](https://www.physics.mcgill.ca/~keshav/555/0%2B1d.pdf).

A spin state space may be a finite-dimensional Hilbert fiber over a point with a
spin-algebra representation. A classical spin configuration space, when requested,
is additional data; do not pretend that assigning the point bundle performs its
quantization. Linking the classical and quantum descriptions requires a declared
construction or supported quantization method.

### 3.4 Field theory is not automatically Fock space

A classical scalar-field bundle over spacetime does not directly determine a
one-particle Hilbert space. Equations of motion, solution space, symplectic data,
and a representation choice may be required. Positive-frequency choices are not
universally canonical. General curved backgrounds need not select a preferred
vacuum or particle interpretation; see [Wald's discussion](https://online.itp.ucsb.edu/online/strings-c03/wald/).

The backend must allow abstract observable algebras, explicit representation
choices, non-Fock representations, and future constrained/gauge constructions.
Initial symbolic field support should favor smeared operators with declared test
spaces and pairings. Point fields remain formal distributions, not automatically
well-defined operators at coincident points.

## 4. Proposed internal contracts

The following names describe responsibilities. They are provisional design names,
not a commitment to exporting every record as a public Julia type.

### Typed morphism kernel and categorical capabilities

Implement a small protocol before choosing a large concrete-type hierarchy:

| Responsibility | Required contract |
| --- | --- |
| Object/context | Fresh or derived identity; category/structure context; parameters and conditions |
| Morphism | Source, target, context, construction; optional action/realization and domain conditions |
| Composition | `compose(f,g)` means f after g; validates codomain(g) against domain(f) |
| Linear enrichment | Scalar ring, parallel-arrow addition, zero arrows, bilinear composition |
| Monoidal structure | Tensor unit, tensor objects/arrows, associator and unitors or an explicit coherent normalization convention |
| Symmetry/braiding | Typed interchange maps and their laws; a braiding need not square to identity |
| Dagger | Contravariant involution; conjugate-linear behavior only where the scalar involution and linear structure are supplied |
| Dualizability | Evaluation/coevaluation and snake identities for supported objects; not inferred from having a vector-space dual |
| Grading | Grade/parity, scalar sign conventions and compatibility with composition/tensor |
| Analytic structure | Domain, continuity/boundedness where known, pairing, trace and completion conditions |

Capabilities are immutable data or dispatched protocols with law witnesses or
explicit trusted declarations. Unknown and unsupported remain separate from false.
Canonical simplification may use only the laws belonging to the expression's
context. Never install process-global laws affecting unrelated expressions.

For an unstructured object, a missing tensor or dagger is an actionable error.
In a linear context, only parallel morphisms can be added. Products of composable
maps retain their order. Preserve binary expression grouping in ordinary
construction; explicit normalization may exploit associativity.

A monoidal context must specify how parenthesized tensor objects are compared.
An internal strict/coherent normal form is acceptable if its associator/unitor
semantics and object keys are documented and tested. It must not collapse physically
different factor occurrences. Test the chosen pentagon/triangle and supported
braiding identities on small typed examples; these tests do not prove coherence for
arbitrary user-supplied contexts.

Generic maps and their descriptors may live below QExpr without becoming another
quantum AST. QExpr is the shared expression language for supported linear morphisms
and abstract algebra terms. It must not imply that every geometric map has a sum,
scalar multiple, Hilbert adjoint, or trace.

### Geometry and analytic data

- **Base descriptor:** immutable identity, display name, point validation, optional
  chart/topology/dimension structure. A discrete site set, a configuration manifold,
  and a time interval share protocols without pretending to share all capabilities.
- **Fiber model:** scalar field; finite/infinite/unknown dimension; vector, Hilbert,
  graded, manifold-valued or other supported structure. Do not require classical
  nonlinear configuration fibers to be vector spaces.
- **Bundle descriptor:** base and fiber data, role, local descriptions, and explicit
  triviality/transition information when supplied. A missing transition specification
  is unknown, not proof of triviality.
- **Analytic structure:** pairings, measures/densities, regularity, domain, quotient
  by null vectors when justified, and completion status. Keep geometric base dimension,
  bundle rank, and state-space dimension separate queries.
- **Map descriptor:** typed source/target plus construction, conditions, and optional
  action. Includes bundle maps covering base maps, pullbacks, inclusions, restrictions,
  and transport; implement only declared capabilities in each milestone.

### Derived quantum spaces

Use immutable construction nodes or a small family of typed constructors with a
shared validation/query protocol. Support declaration/fiber, sections, Hilbert
sections, dual, direct sum, tensor, subspace/sector, and Fock constructions.

Provide internal queries such as context, optional geometric origin, construction, scalar ring,
analytic capabilities, state-space dimension, support identity, representation,
and conditions. Avoid a global mutable registry of spaces or algebra ownership.

An abstract Hilbert object can be declared without selecting a wavefunction
realization. It may also have an explicit point-bundle realization; that is an
available construction, not a compulsory encoding of every object. When geometry
or a richer realization is supplied, validation and operations must use its actual
structure rather than treat it as decorative provenance.

### Operator domains and generalized states

Input/output Hilbert signatures do not by themselves specify the domains of
unbounded operators. Keep analytic operator domains and invariant-domain conditions
separate from subsystem boundaries. Canonical commutator identities are formal
relations on an appropriate shared domain, not claims that all products are defined
on every Hilbert vector. Finite-dimensional examples can discharge these conditions;
infinite-dimensional examples must retain stated assumptions.

Likewise, a position eigenket is a generalized functional, not an ordinary L2
vector. Retain the existing generalized-state API through declared test-space/dual
or rigged-space conventions. Point evaluation of a general L2 equivalence class is
not available automatically: require a suitable representative/regularity or a
formal distributional interpretation. Taking a bundle fiber and evaluating a
section at that fiber are different operations.

### Algebra presentations, relations, and rewrite strategies

Split the current combined algebra/rule machinery into explicit responsibilities:

1. **Presentation:** scalar ring and involution where applicable; typed generators,
   permitted words, and defining relations. For multiple objects, generator arrows
   have different sources/targets; for an ordinary algebra they are endomorphisms
   of its abstract algebra object. Equality relations must have parallel sides.
2. **Structural laws:** composition/linearity/tensor/dagger laws contributed by the
   chosen context, independently of a physical algebra presentation.
3. **Representation:** a structure-preserving map into endomorphisms or a compatible
   multi-object morphism context. It maps units, sums/scalars where appropriate,
   and composition; a star representation also preserves the involution/dagger.
4. **Rewrite strategy:** oriented, scoped rules used to simplify or normalize terms.
   Term ordering, budgets and termination guards belong here, not to the physical
   definition of the algebra.
5. **Representation-specific action:** state-family actions, realization-specific
   identities, domains, conversions and supported operator kernels.

Examples of presentation relations, before choosing a Hilbert representation:

```text
Free algebra:      AB and BA remain different words; no relation imposed
Canonical:         XP - PX = i*hbar*1
Pauli:             sigma_x*sigma_y = i*sigma_z  (with the other defining relations)
Bosonic:           a*a_dag - a_dag*a = 1
Fermionic:         c*c_dag + c_dag*c = 1, together with same-mode nilpotency
```

A strategy may orient the canonical relation as `PX -> XP - i*hbar*1`.
The reverse equality remains mathematically valid, but adding both directions to
an uncontrolled rewrite loop is not a valid normalization algorithm. General
presentations need not admit a supported terminating/confluent normal form. Failure
to reduce two terms to the same form is not proof that they are inequivalent.

Record rule provenance: structural law, defining relation, explicitly trusted
extension, or representation-specific relation. Existing `QAlgebraRules`/native
SymbolicUtils callbacks remain available through scoped trusted adapters; a callback
is not automatically a theorem checker. Validate types, contexts, domains and
resource bounds on its results. Cache keys include presentation, representation
and strategy identity/version or immutable content.

A representation can be nonfaithful. For example, an evaluation representation of
a free algebra may send a generator to zero. That does not add `generator = 0` to
the free presentation. Relations true only in a selected spin representation stay
there and cannot leak into the universal angular-momentum algebra.

Small finite-matrix representations should check all supplied defining relations.
Infinite-dimensional representations may carry explicit domain/representation
assumptions; do not certify a nonzero CCR commutator by finite matrices on the full
truncated space. Preserve existing eigenfamily and conversion hooks on represented
objects during migration.

### QExpr integration and map realizations

The current `sig::Signature` uses only space supports. Add enough immutable typing
context to express an abstract algebra term or general supported linear arrow
without fabricating a HilbertSpace. Prototype an abstract-object-aware Signature
and an expression-context mechanism; choose their concrete layout at phase 1.
Keeping QExpr as the public AST is required, keeping all four fields byte-for-byte
unchanged is not. Context must participate in equality/hash, validated reconstruction,
substitution, scope and rule dispatch. Avoid mutable side tables.

Represented endomorphisms retain today's operator ergonomics. Proposed explicit
composition/tensor operations distinguish f after g from tensoring independent
arrows; the existing `*` convenience delegates to those operations in its declared
legacy context. It must not guess general categorical composition from geometry.

An operator may be abstract, multiplication, differential, integral, or supplied by
another realization. Not every operator on sections is a fiberwise bundle map.
Differential operators require regularity/domain information; integral operators
require kernel/source/target and measure information. Implement finite multiplication
and kernel examples initially; preserve canonical differential operators formally
with their stated domains rather than claim a general PDE engine.

Not all densely defined unbounded operators form a category closed under arbitrary
composition. A supported context must choose a common invariant domain or retain
explicit composability/domain conditions. Formal arrow composition does not prove
that an analytic composition exists. Adjoints of unbounded operators have their own
domain obligations.

A functor/construction adapter states which structure it preserves. Do not call
arbitrary space constructors functors without specifying their action on morphisms.
Specify variance and analytic restrictions for dual, pullback and Fock constructions;
a generic unbounded map must not acquire an unrestricted Fock lift automatically.
Only implement lifts with a supported mathematical contract.

### Theory description

A minimal immutable theory record references:

1. Typed object/morphism contexts and optional configuration/field geometry.
2. Optional classical phase/symplectic/action data.
3. Observable-algebra declarations.
4. Chosen quantum representation and state space, when supplied.
5. Dynamics and explicit time/parameter conventions.
6. Statistics, constraints, symmetries, domains, and unresolved assumptions.

Allow an algebra-first theory with no state-space representation. An algebraic
state is a normalized positive linear functional on a suitable star algebra;
this differs from a ket. Finite examples can validate such functionals directly.
Do not claim a general GNS implementation or analytic positivity decision procedure.

Constructing the theory record validates supplied compatibility; it does not
quantize classical inputs. Initial executable dynamics can use explicitly supplied
representations and Hamiltonians. A future quantization protocol must identify its
supported input class, method, choices, and failure conditions rather than promise
a universal map.

## 5. Identity, supports, tensor order, and statistics

This is the highest-risk part of the migration because it affects expression hashes,
rule scopes, contraction, caches, and every normalizer.

### Identity policy

- Fresh declarations remain distinct even when names and dimensions match.
- Repeating a derived construction from identical immutable inputs produces an
  equal result according to a documented canonicalization policy.
- Construction keys include mathematically relevant choices: measure/domain,
  completion convention, statistics, representation, and occurrence identity.
- Include category/context, presentation, scalar structure, and representation in
  expression/typing identity where they affect meaning. Isomorphic contexts are not
  silently interchangeable.
- Display names never determine identity. Hash equality is not an equivalence test.
- Structural expression equality remains cheap; equality modulo declared relations
  is an explicit operation with a possibly unresolved result.
- Equivalent spaces use explicit equivalence maps. A change of basis does not create
  an invisible rewrite equating differently realized spaces.
- No long-lived object is mutated after becoming a dictionary key. Caches are local
  or keyed by complete immutable construction/representation data.

### Space model versus subsystem occurrence

Two particles may use the same one-particle model while occupying distinct tensor
slots. Introduce explicit occurrences/support labels so repeated use of a space
model does not collapse those slots. Preserve the current error for accidentally
repeating the same support in a boundary; provide an intentional way to create two
occurrences of one model.

Keep existing `HilbertSpace` declarations usable as unique support handles during
compatibility. Their internal model/root is distinct from the support occurrence.

### Tensor and exchange policy

The current bosonic/ungraded API treats a boundary as an unordered support set.
Preserve that behavior for existing code, but retain explicit factor/occurrence
information for representations and basis export. Do not interpret UUID sorting
as a numerical tensor basis order.

Introduce an exchange protocol before adding fermionic operators. Existing
independent ungraded operators commute only under the legacy API's explicit ordinary
tensor-product embedding convention. Preserve that convention in adapters, not as a
universal rule for any arrows with distinct supports. Odd fermionic operators require graded exchange, and
unknown parity cannot be guessed. Gate unsupported graded normalization with an
error until every relevant product, adjoint, normalizer and contraction supports it.

Audit the generic normalizer, occupation normalizers, mixed-spin normalization,
ambient embedding and display factor suppression together. A correct generic
exchange function is insufficient if a specialized path still swaps factors freely.

A tensor unit/associator does not supply a swap. A braided context does not supply
an involutive swap unless symmetry is separately declared. Disjoint spacetime or
lattice labels do not imply commutation; locality or a tensor embedding must justify
it. In particular, symmetry of the ambient category does not make End(H) commutative.

A finite two-mode CAR implementation is an acceptance milestone for the new backend;
full fermionic fields and new SW solvers are outside that milestone. Numerical tensor
conventions, when tested, must use an explicit order and independently check signs.

### Duals and adjoints

Distinguish the linear dual, conjugate space, and Hermitian adjoint. The Riesz
identification uses inner-product structure and has an antilinearity convention.
Preserve the current bra-ket API on Hilbert representations; do not extend its
adjoint semantics automatically to arbitrary classical section spaces. Dagger
structure may also be declared abstractly without a concrete inner product.
A dual vector space, a categorical dualizable object, and a dagger are different
capabilities. Do not insert cups/caps or a total trace on every infinite-dimensional
Hilbert object. Evaluation and coevaluation require the supported duality data;
analytic traces additionally require their domain/trace-class conditions.

## 6. Public API migration

Keep current names callable wherever their semantics are unambiguous. The table
specifies targets, not final constructor signatures.

| Existing API | Target meaning | Compatibility approach |
| --- | --- | --- |
| `HilbertSpace(name; dimension, algebra)` | Declared Hilbert object, optional point-bundle realization, explicit algebra representation and support | Preserve call syntax and fresh identity through a wrapper/adapter initially |
| `ContinuousSpace(name)` | Standard single canonical degree of freedom with an explicit configuration-line/Schrödinger model and dimensionless convention | Preserve x,p,a,adag,n and existing families; expose the construction via queries |
| `Bundle(name, base; dimension, algebra)` | Legacy linear quantum bundle declaration with explicit assumptions and a representation attachment | Adapter documents how missing role/analytic information is supplied or left unknown |
| `fiber(B,x)` | A typed fiber of B over a validated point | Preserve repeated-construction equality; distinguish unknown symbolic membership from invalid concrete membership |
| `SectionSpace(B)` | A section-space descriptor with specified or explicitly unresolved regularity | Keep formal expressions available; require an analytic structure for Hilbert-only operations |
| `FockSpace(H; statistics)` | Bosonic/fermionic Fock construction over a declared one-particle Hilbert space | Validate statistics and required structure; explicit legacy assumptions where old inputs were underspecified |
| `TensorSpace(...)` | Tensor construction on explicit subsystem occurrences | Preserve old ungraded behavior; add explicit ordering/exchange choices where necessary |
| `SectorSpace(H,label)` | A formal sector unless a selector/inclusion is supplied | Do not invent projection or reduction from a label alone |
| `operator`, `ket`, `bra`, `density` | Existing QExpr factories in declared compatible contexts, with represented state APIs preserved | Preserve scalar/normalization/property behavior and improve domain errors |
| `operators`, `modeoperators`, `eigenfamily` | Access through a chosen algebra representation | Preserve standard field names and family behavior through adapters |

New abstract-algebra/morphism declarations must identify their context explicitly.
Do not overload a legacy operator call to manufacture a representation the caller
did not provide. Public names remain provisional until the first small kernel
prototype validates typing, error behavior and extension ergonomics.

Retaining constructor syntax does not require immediately deleting existing Julia
concrete types. First make wrappers delegate to the shared construction protocol;
then migrate internal concrete-type dispatch to capabilities. Type changes that
break downstream `isa`/method dispatch require a documented breaking release.
Ordinary factories use lowercase names; capitalize actual public types and their
constructors, following the project convention.

Do not silently reinterpret old field examples. Audit each intended one-particle
space, lattice subsystem space, and measure separately. If an old construction is
ambiguous, make that example explicit and provide a migration error/deprecation
message rather than infer a physical model from a printed name.

## 7. Implementation phases and gates

Each phase is a reviewable change with a recorded contract and test gate. Design
later interfaces early, but do not migrate advanced solvers before a small complete
categorical/algebraic calculation works. Names here specify ownership, not a list
of empty files to create in advance.

### Phase 0 — Baseline and semantic decisions

Inventory current concrete dispatch, support/hash keys, rewrite callbacks, and
all cross-support swaps. Reverify the recorded suite, examples and notebook.
Finalize typing of abstract algebra expressions, scalar centrality, context identity,
legacy tensor conventions, and the distinction between laws and strategies.

Gate: migration table and baseline exist; neither global hash changes nor blanket
replacement of `AbstractSpace` precedes these decisions.

### Phase 1 — Typed morphism kernel and capabilities

Implement immutable object/context and morphism descriptors, source/target,
identities, ordered composition, parallel-arrow linear combinations in a declared
scalar context, and an initial monoidal/dagger capability protocol. Decide how QExpr
and Signature carry abstract-object typing and context without a fake HilbertSpace.
Keep abstract associative composition distinct from chosen tree grouping.

Gate: ill-typed composition/addition fails; AB never becomes BA by default;
identity/associativity/linearity hold in the declared context; absent dagger/tensor
fails. Reconstructing, substituting and hashing a QExpr preserves context. Include
a small non-linear map context to demonstrate that the kernel does not assume all
morphisms are quantum operators. Tensor unit/associator conventions are explicit.

### Phase 2 — Presentations, rewrite strategies, and representations

Implement a free associative algebra over the current supported central scalar
system, typed relation declarations, scoped rewrite strategies and a representation
protocol. Add abstract Pauli and canonical examples, a finite Pauli realization,
and representation-specific state/action adapters. Implement explicit composition
of supported representation/structure-preserving maps, not a universal functor engine.
Keep existing trusted rule callbacks usable through an explicit adapter.

Gate: abstract algebra calculations work without geometry or Hilbert declarations;
relations have parallel sides; cycles/budgets are guarded; strategy choice does not
change declared relations. A nonfaithful evaluation representation does not export
its extra identities back to the free algebra. Pauli matrices independently verify
relations and representation preservation of unit, sums, products and involution.
A generic commutator retains its ordered terms; different printed generator names
alone do not attach a nonzero property. A supported free-algebra normal form may
establish nonzero results using its explicit independence assumptions.

### Phase 3 — Geometry, sections, and analytic structure

Initial finite implementation delivered 2026-12-09; continuous analytic structures remain explicit declarations.

Add point, finite discrete and declared continuous bases, fibers/bundles, typed maps,
and their capability adapters. Distinguish roles, formal sections, Hilbert sections,
regularity, pairing, measure, domain and completion assumptions. Connect existing
index measures to domains without identifying them by name. Implement finite
multiplication/kernel operators; retain continuous/differential operations formally
where analytic implementations are unavailable.

Gate: identity and map composition work in their proper contexts; L/2L/2^L section
versus local-state examples distinguish constructions; incompatible measures/maps
fail; arbitrary L2 point evaluation and unsupported unbounded compositions fail
or preserve explicit conditions. No geometry is fabricated for abstract algebras.

### Phase 4 — First physics migration: spin and oscillator

Initial single-space adapters delivered 2026-12-09; see `docs/src/geometric_models.md`.

Route `HilbertSpace`, `ContinuousSpace`, Pauli/canonical generators and standard
families through the new context/construction/representation protocols. Expose
point-bundle and configuration-line realizations where requested; an abstract
Hilbert declaration remains a legitimate object. Preserve current call syntax with
adapters and do not force a particular analytic realization on every old declaration.

Gate: abstract presentation to finite spin representation to QExpr calculation
works end to end. A geometric oscillator realization reaches the same public
operations, with canonical domains/units explicit. Existing single-space state
and algebra tests pass. This is the first physics checkpoint before broad migration.

### Phase 5 — Composite structures, occurrences, and coherent maps

Initial finite complex implementation delivered 2026-12-09. See
[composite models](../src/composite_models.md) for the supported scope and
[progress checklist](migration_progress.md) for remaining checkpoints.

Implement explicit model occurrences, finite direct sums, tensor objects/arrows,
duals, embeddings and projector-backed versus formal sectors. Preserve legacy
ungraded signatures via an explicit ordinary tensor context. Separate fiberwise,
external and state-space tensor products. Implement supported associators, unitors,
symmetry and capability checks; test duality only for declared dualizable objects.

Gate: repeated copies remain distinct; rectangular composition and contractions
work; finite coherence and snake identities hold with correct types. An arbitrary
context cannot swap factors; symmetric tensor embeddings can justify independent
commutation without commuting arbitrary endomorphisms. Partial trace requires a
valid factorization/trace contract. Current composite notation remains stable.

### Phase 6 — Statistics, exchange, and Fock constructions

Finite checkpoint implemented 2026-12-09. See [Fock models](../src/fock_models.md)
for explicit cutoff, parity, lift and unsupported-path contracts.

Implement finite-mode bosonic and fermionic Fock constructions and supported
morphism lifts. Thread explicit exchange policies through every normalizer and
contraction path. Add a non-symmetric braided test context to prevent treating every
braid as an involutive swap; a general anyon solver is not required. Specify the
analytic domain of each supported Fock lift and reject unsupported inputs.

Gate: finite two-mode CAR and parity signs match independent matrices; CCR tests
respect finite truncation boundaries; adjoints and antisymmetry work. Bosonic
Fock/direct-sum versus tensor equivalences are explicit maps. Unknown parity,
unsupported braiding or unbounded lifts cannot silently use bosonic rules.

### Phase 7 — Migrate analytic operations and solvers

Supported fixed-object/finite checkpoint implemented 2026-12-09; see
[typed calculus](../src/typed_calculus.md) for capability contracts and retained
legacy specialization boundaries.

Adapt state/observable constructors, TermInterface, substitution, traces, display,
normal forms, occupation functions, series, SW and frames through the shared
protocols. Where valid, polynomial/commutator operations should also work on abstract
algebra terms; state action, positivity and spectral solvers require the appropriate
representation/capabilities. Preserve existing mathematical algorithms and error
contracts. Define which parameters may vary without changing typing/context.

Gate: the full baseline passes in the legacy-compatible context. Context and
representation identities survive caching and reconstruction; no rule leaks between
presentations or realizations. Variable-fiber differentiation requires identification
or transport; fixed-space frames preserve their existing derivative sign and units.
Negative capability/domain tests accompany the normalizer and every specialized path.

### Phase 8 — Theory contexts and application extensions

Implementation: [extension guide](../src/theory_extensions.md). Validation is
tracked in [migration progress](migration_progress.md); unsupported extensions
are consolidated in the [future roadmap](future_roadmap.md).

Add a minimal theory record with optional geometry/representation; finite algebraic
state examples; mechanics history/state-space roles; lattice constructions; a declared
smeared free-field example; and an explicit parameter-fiber transport example.

Add two small extension demonstrations:

- A finite region-inclusion diagram with observable-algebra inclusion maps, composed
  embeddings and a separately declared locality relation. Isotony alone must not
  make disjoint-region observables commute. This is a testable QFT interface, not a
  completed continuum local-net implementation.
- A supported commutative polynomial-ring map and module map showing typed scalar
  restriction/base change and contravariant coordinate pullback where declared.
  Use existing scalar tools or a narrow formal adapter; a general algebraic-geometry
  dependency is not required by the core.

Gate: single-particle, lattice, abstract operator-algebra, and field examples use
the same kernel without forcing a common realization. Algebra-first theories can
omit geometry and Hilbert space; module maps do not acquire Hilbert adjoints; missing
quantization/transport/locality data are not invented. The ring example tests map
variance and composition explicitly, not just descriptors bearing geometric names.

### Phase 9 — Compatibility, documentation, and release

Migrate all examples, preserve convenience APIs where valid, and document changed
concrete types, context identity, algebra presentations, strategy contracts,
representations, domains, statistics, and saved-expression limitations. Refresh all
notebook outputs with the aligned helper preserved. Remove transitional duplicate
implementations after the common protocol is in use; retain intentional adapters.

Gate: full suite, scripts, notebook, extension examples, link/API audit and performance
comparisons pass. Every supported object/expression uses the common typed construction
framework, with geometry required only by constructions claiming it. Record any
narrowed capability scope explicitly. Preserve the UUID; document a pre-1.0 minor
version change when concrete API contracts break.

### Phase dependencies and useful stopping points

```text
0 -> 1 -> 2 -> 3 -> 4 -> 5 -> 6 -> 7 -> 8 -> 9
```

Phases 1–2 are the first architectural checkpoint: typed abstract algebra expressions
and a concrete representation must work before the geometry migration becomes large.
Phase 4 is the first spin/oscillator checkpoint. Phase 7 restores complete existing
application behavior. Phase 9 completes the switch. No later feature should force
weakening an earlier typing or exchange invariant to make an example pass.

## 8. Suggested source ownership and load order

```text
src/structure/      contexts, objects/morphisms, capabilities, coherent maps
src/geometry/       bases, fiber models, bundles, typed maps, analytic data
src/spaces/         derived spaces, construction identity, occurrences, signatures
src/algebra/        presentations, relations, strategies, representations, normalizers
src/theories/       optional geometry, algebras, states/representations, locality, dynamics
src/qexpression/   QExpr, validated constructors/composition, display, scalar bridge
src/states/        state families and pairings on represented spaces
src/indices/       binding, measures/domains, formal distributions and accumulation
src/operations/    existing analytic operations through migrated protocols
src/series/        existing coefficient engine and function rules
src/perturbation/  existing block/transition selection and generator solvers
```

Keep one package module with explicit includes. Pure object/context, capability,
and typing descriptors load first. Geometry and space descriptors can depend on
that layer without depending on QExpr. A representation descriptor can reference
objects and algebra identities without storing eagerly constructed operator trees.
QExpr loads after the typing descriptors; expression-valued relations, strategies,
representations and actions load after QExpr. Theory records with expression-valued
dynamics load later. Separate descriptors from execution to avoid include cycles.

If measure definitions are needed before spaces, move only the pure definitions
and adapt index operations. Do not create global mutable lookup tables to work
around a circular type dependency. Expose small extension protocols rather than
require all extensions to subclass a giant category hierarchy.

Do not scaffold empty folders or introduce a second public quantum AST. Prototype
QExpr's context-aware typing first; any field/signature change must preserve validated
construction, TermInterface round trips, scalar embedding and display. It is an
explicit migration contract, not an incidental implementation detail.

## 9. Acceptance matrix

| Area | Required positive cases | Required rejection/distinction |
| --- | --- | --- |
| Typed kernel | Identities, ordered composition, parallel addition in a linear context | Ill-typed composition; undeclared tensor/dagger; arbitrary AB/BA swapping |
| Presentations | Free and constrained algebras without representation; scoped relations | Different generators are not assumed noncommuting as a theorem; unresolved equality stays unresolved |
| Strategies | Alternative valid orientations; provenance and budgets | Rewrite cycles; invalid signatures; assuming arbitrary confluence |
| Representations | Finite Pauli model; nonfaithful evaluation; algebraic states | Representation-specific equations leaking into abstract presentations |
| Coherence | Typed unitors/associators; supported snake and braid laws | Assuming every braid is symmetric or every object dualizable |
| Geometry | Point, finite base, declared continuous base; typed maps | Invalid points; unrelated bases; absent connection |
| Identity | Fresh declarations; reproducible derived constructions; immutable hashes | Same printed name is not equality; isomorphism is not identity |
| Analytic structure | Finite weighted sections; formal declared L2 space | Missing Hilbert data cannot justify adjoint/norm/completion claims |
| Mechanics | Point-fiber spin; canonical oscillator; explicit history/state-space roles | Time base is not configuration base |
| Composite systems | Distinct copies; tensor/direct sum; embeddings; partial trace | Local tensor dimension differs from section-space dimension |
| Statistics | Bosonic finite modes; two-mode CAR; parity-aware exchange | Unknown statistics, parity, or unsupported reorderings |
| States | Named/family states, generalized labels, exact overlaps, constraints | Delta-normalized states cannot be unit-normalized |
| Operations | Normal forms, commutators, series, derivatives, frames and SW | Unsupported variable-fiber differentiation; unproven identifications |
| Fields/locality | Declared free-field representation; smeared pairings; finite region diagram | Disjoint region labels do not by themselves imply commutation; coincident products remain unsupported |
| Algebraic-geometry extension | Polynomial-ring/module adapter; coordinate pullback variance | A ring/module is not implicitly a Hilbert space; no scheme/cohomology claim |
| Compatibility | Existing scripts and notebook; custom algebra/series/solver extensions | Deprecated ambiguity produces guidance rather than changed physics |

Test semantic results rather than arbitrary UUID order or transient type layouts.
Use independent finite-dimensional matrices for signs, contractions, embeddings,
fermionic conventions, frame connections and perturbative residuals. For infinite
bosonic models, compare away from finite-truncation boundaries.

Keep a small performance benchmark set: space construction/hash, repeated generator
creation, normal-form collection, a degree-five conjugation, and representative
occupation/mixed SW examples. Compare cold loading and warmed execution separately.
Establish tolerances from the baseline rather than inventing wall-clock promises.

## 10. Risk controls and stopping points

| Risk | Control |
| --- | --- |
| Replacing a bundle hierarchy with an equally rigid universal category hierarchy | Small capability protocols and independent abstract-algebra/nonlinear-map examples |
| Treating relations as arbitrary rewrite callbacks | Separate presentations from strategies, keep provenance and trusted-adapter boundaries |
| Representation identities contaminate the abstract theory | Nonfaithful representation tests and context-complete cache keys |
| Categorical syntax overstates analytic closure or duality | Explicit domains, supported contexts and dualizability/trace gates |
| Merely wrapping the old spaces without mathematical consequences | Require finite-section dimension/pairing tests, explicit occurrence maps, and observable use of representation data |
| Incorrect universal section-to-Fock pipeline | Distinct bundle roles and optional Fock; explicit free-field representation choices |
| Hash/identity churn corrupts caches or rule scopes | Immutable keys, paired compatibility tests, no mutation or global interning |
| Fermionic errors hidden by bosonic normalization | Exchange audit across every normalizer; finite CAR matrix oracle; unsupported paths reject |
| Analytic metadata appears to prove existence/completeness | Track declared/derived/unresolved facts and expose assumptions in inspections/errors |
| Scope expands into general differential geometry or quantization | Restrict initial executable cases; keep extension contracts and explicit unsupported operations |
| Existing SW work becomes coupled to new geometric details | Migrate support/representation queries first and retain solver protocols |
| A partial rewrite leaves two incompatible constructions | One common protocol, temporary adapters, explicit deletion/deprecation gate |

Stop at the phase checkpoints described above to review the actual construction
paths and migration cost. If a change fails its gate, fix or revert that isolated
change; do not lower assertions or change unrelated algebra to fit a new hierarchy.
The first implementation deliverable is the small typed kernel and abstract-algebra
representation example, followed by the geometric physics slice.

## 11. Explicitly deferred capabilities

The switch does not implement arbitrary geometric quantization, interacting
continuum QFT, renormalization, general gauge reduction/BRST, infinite tensor
products, arbitrary direct-integral analysis, numerical manifolds/PDEs, or quantum
gravity. It also does not implement a general scheme/sheaf engine, derived or higher
categories, automated theorem proving, arbitrary relation completion, or every
braided/anyon theory. Their absence must not be disguised by constructors bearing
those names.

The architecture should leave room for nontrivial bundles, algebraic states and
non-Fock representations, connections, constrained systems and richer geometric
objects. It does not claim an ordinary bundle model already represents every such
theory faithfully. Add those capabilities with their own mathematical contracts
and verification plans after the foundational switch.

## 12. Decisions to settle at the first implementation review

Recommended defaults for the implementation plan are:

1. Use a small typed object/morphism kernel with explicit capabilities, not a
   requirement that every object originate from a bundle or Hilbert space.
2. Preserve QExpr as the shared quantum/algebraic AST, but allow an intentional
   context/signature layout change to support abstract terms correctly.
3. Assume no operator commutation relation by default. Preserve central Symbolics
   scalar coefficients in the existing linear contexts; a noncommutative coefficient
   ring would require its own explicit contract rather than accidental reuse.
4. Separate presentation relations, structural laws, representations and oriented
   rewrite strategies. Keep existing callbacks as scoped trusted extensions.
5. Preserve old constructor calls through adapters with explicit legacy tensor and
   Hilbert assumptions. Migrate concrete-type dispatch deliberately.
6. Distinguish object/model identity, support occurrence, structural term equality,
   equality modulo relations, and isomorphism/equivalence maps.
7. Include finite CAR and a non-symmetric braided typing test, without expanding
   the milestone into general fermionic/anyon field theory or new SW solvers.
8. Require analytic structure for Hilbert/domain claims and treat bundles as actual
   geometric constructions. Permit abstract declared Hilbert and algebra objects.
9. Include algebra-first theory records and narrow ring/module and local-algebra
   extension examples. Do not introduce universal automatic quantization.
10. Begin with phases 0–2, then demonstrate the spin/oscillator path through phases
    3–4 before migrating the remaining backend.

Completion means all phase gates pass, supported objects and expressions use the
common typed construction framework, abstract and represented calculations remain
distinct, and existing results retain their documented meaning. Geometric,
categorical and algebraic extension points must be exercised by real small examples.
It does not mean all quantum theory, algebraic geometry, or category theory has
been implemented.
