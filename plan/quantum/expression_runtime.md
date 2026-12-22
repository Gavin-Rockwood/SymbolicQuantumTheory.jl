# Quantum expressions and explicit realization

**Goal.** A physicist should be able to declare a theory,
compute with its rules and decide later whether to construct a mathematical
representation. Start with canonical mechanics. Use field theory examples
to test the design before adding shared abstractions.

## What a calculation needs

Consider the [coupler transition](joint_action_simplification.md#matrix-elements-with-symbolic-coefficients).
After normal ordering, the contribution of a number operator to the
energy of a product state follows from two declarations.

$$
N_c|n_c\rangle=n_c|n_c\rangle,\qquad
\langle m_j|n_j\rangle=\delta_{m_j n_j}.
$$

The commutator was useful during ordering. The matrix element now needs
the occupations, actions, overlaps and scalar coefficients. Neither step
requires constructing the full tensor product. A later request for
`generate_map` can build the corresponding maps if their domains permit it.

The same distinction matters for a smeared field $\Phi(f)$. One can
compute a commutator using a declared causal relation before choosing a
state, a vacuum or a Hilbert space representation. Choosing a representation
should be an explicit additional operation.

## Separate the choices

Keep `QExpr{F}` with a single type parameter. Let **F identify the rules
for forming expressions**. Supply the other choices as immutable data only
where needed. The rows describe responsibilities. Existing types can
carry several of them.

| Choice | Question it answers | Examples |
| --- | --- | --- |
| Formalism | Which operations are meaningful and how do they compose? | Canonical operators, local field observables, bordisms |
| Theory and instance | Which generators, relations and parameters are in force? | One oscillator, a gauge group and matter content, a conformal operator spectrum |
| Background | Where are the objects defined? | A finite set of sites, a curved spacetime with bundles, an oriented surface |
| State or representation | How do we obtain a value or a concrete operator? | A Fock state, an expectation functional, a representation on a space of states |
| Calculation | What facts or approximations are allowed here? | Positive energies, separated supports, a chosen expansion channel or cutoff |

Gauge symmetry, conformal symmetry and topological invariance can overlap.
Avoid a mandatory hierarchy with exclusive `GaugeQFT`, `CFT` and `TQFT`
branches. For example, a theory with both gauge and conformal constraints
can use the same local observables. A bordism description of a topological
theory can use its own formalism because the composition law changes.
An explicit translation connects different descriptions of the same theory.

## Source boundaries

| Owner | Responsibility |
| --- | --- |
| [Core](../../src/core/core.jl) | Independent spaces, maps, relations and mathematical constructions. Add geometry here when it has a consumer. |
| [Shared expressions](../../src/quantum/expressions/qexpr.jl) | Operation and immutable operands, formalism dispatch, rebuilding, binding and consistent equality and hashing. |
| [Shared algebras](../../src/quantum/algebras/algebras.jl) | Namespaces, reusable instances and dispatch to the formalism's declaration compiler. |
| [Each formalism](../../src/quantum/formalisms/) | Atom data, allowed operations, compatibility checks, conditions, local rules, notation and optional realization. |
| [Algorithms](../../src/quantum/algorithms/) | Reusable calculations given the operations they use. A commutator algorithm needs a bracket and linear combinations. It needs no universal ket type. |
| [Package assembly](../../src/SymbolicQuantumTheory.jl) | Select defaults and load independent formalisms. An optional translation can depend on both participating formalisms. |

Keep the existing [selector](../../src/quantum/interface.jl) and
`compile_quantum_algebra` hook. A formalism can leave `QAlgebra.space`
empty and keep theory-specific data in its prepared context. Do not invent
a Hilbert space to fill this slot. Keep canonical shorthand for `@algebra`.
Use an explicit formalism selector for new vocabularies. Shared code
must load and run with canonical mechanics omitted.

### Construction and evaluation

1. **Declare.** Validate the declaration, prepare rules in priority order
   and record their hypotheses. A derived rule records its source and
   the assumptions used. An asserted physical law remains an assumption.
   A well-typed declaration alone does not prove the law. Check variable
   labels and parameter-dependent conditions when binding actual values.
2. **Construct.** Build an atom or a composite from operands. Compute
   cheap metadata with the formalism's existing `expression_metadata`
   hook. Check compatibility using local data. Reject a known dimension,
   background or boundary mismatch. Keep an unresolved mathematical
   condition attached to the expression.
3. **Compute.** Match prepared rules, check their premises against scoped
   facts and apply only justified rewrites. Preserve unresolved conditions
   even when a coefficient vanishes. Keep ordinary simplification independent
   of formal realization. A calculation with too little evidence stays
   symbolic or reports the missing premise when a concrete answer is required.
4. **Realize explicitly.** Canonical `generate_map`, `interpret` and
   structure diagrams can build formal objects. Keep `.core` available
   for inspecting the validated algebra. Other formalisms may produce a
   different mathematical object or support no realization. Give a clear
   error for unavailable operations. Never guess a representation.

### What changes in canonical mechanics

[State families](../../src/quantum/formalisms/canonical/states/families.jl)
now construct an immutable [canonical atom](../../src/quantum/formalisms/canonical/atoms.jl)
for each label. The atom shares the family's validated signature and
declarations. A single set of accessors reads labels, roles, signatures
and domain restrictions from atoms and explicitly imported maps.
Use `generate_map(expr)` when the calculation needs a core map. The
internal contents of `expr.arguments` can change with the formalism.

| Expression | Canonical representation |
| --- | --- |
| `ket(:ψ, H)` | General ket label, system, pairing and declared properties |
| `b1.fock(2)` | State family reference, immutable label tuple and bound system |
| `b1.a` or `b1.D(α)` | Operator identity, system, parameter tuple and declared signature |
| `b1.a'` | Existing adjoint operation on the operator or an explicitly declared partner |
| Scalar or typed zero | Exact coefficient or zero with the required endpoints and pending conditions |

Share immutable signatures and declaration data across occurrences.
Reuse [family references](../../src/quantum/formalisms/canonical/states/labels.jl).
Avoid a separate recursive expression type for every operator. A canonical
signature must distinguish the scalar unit from a physical one-dimensional
system and retain restrictions on the operator domain.

Preserve `operator(existing_map)` as an explicit import. Read the signature
and restrictions once at import. Keep the original object available to the
realization adapter for a faithful round trip. Treat an opaque imported
operation symbolically when the declaration supplies no action.

Preserve the existing distinction between mathematical equality and rule
binding. Different sites and basis families remain distinct. A coefficient
override cannot share a reduction cache just because the operands print
alike. Use the declaration, binding and relevant facts in a cache key or
limit the cache lifetime to one calculation with that context. Recompute
metadata on substitution and recheck the resulting endpoints. Keep
positions and order intact for written-word selectors like `keep_only`.

### How little should be shared

Keep `+` and `*` flat and associative wherever those operations are
defined. Flattening keeps written order. Each formalism decides which
products are legal and which factors can move past one another. Canonical
mechanics can group independent systems. A field theory needs evidence
for an exchange, including any sign or braiding data. Distinct labels
alone supply none.

Preserve distinctions that would be lost by flattening. A time-ordered
product, integration, operator product expansion (OPE), path ordering or
gluing with a specified identification can have its own operation and
operands. An associative composition can still be flattened if every
identification survives. Make adjoints, traces, tensor products and
partial traces explicit choices of the formalism. Review the shared
arithmetic and held adjoint defaults when testing the second formalism.
Reject unsupported operations before constructing misleading expressions.

Keep three questions separate when implementing a second formalism.

| Question | Canonical example | Field theory example |
| --- | --- | --- |
| Where is the expression supported? | Participating systems, including closed overlaps | Regions or test section supports |
| What can compose with it? | Open bra, ket and operator endpoints | Compatible fibers or identified boundaries, when relevant |
| What can be exchanged? | Independent tensor factors | A specified exchange law with its hypotheses established |

For example, a local observable can have support without any open boundary.
Two operators on the same pair of fibers can depend on different paths.
Put the path in the operands so equality, substitution and hashing retain
it. A derived support estimate can live in metadata. Preserve binder scope
and bound-variable renaming when replacing field arguments.

## Field theory design checks

**Deferred.** Revisit these sketches when planning field theory. The
current [many-body work](roadmap.md#f-many-body-systems) lives in
canonical mechanics and has no dependency on these examples.

These are future acceptance examples. Use small test formalisms with
declared facts first. Each example must also run with a missing hypothesis.

### Curved backgrounds in arbitrary dimension

Start with local observables on a declared background $M$ of dimension
$d$. The theory specifies admissible dimensions and geometric structure.
Store dimension as background data, distinct from the dimension of a
representation, a tensor rank and a state count. Permit symbolic $d$ in
identities that allow it. Require concrete evidence before enumerating
components or using a dimension-specific identity.

Reuse [bundles](../core/geometry/fiber_bundles.md) and
[sections](../core/geometry/sections.md) as geometry becomes available.
Start with named regions, chart transitions, test sections and declared
embeddings. Introduce a metric, signature, orientation, spin structure,
boundary conditions or a connection only when required. Avoid an implicit
global chart, preferred time coordinate, flat metric or fixed $3+1$ split.
Keep spacetime indices, internal indices and integration variables distinct.
Substitution under an integral must avoid capturing a free index.

For a bosonic local theory, simplify $[\Phi(f),\Phi(g)]$ to zero with
established spacelike separation of supports. Leave it unresolved for
merely disjoint regions. Transport both test sections along an admissible
embedding before comparing observables on different backgrounds. Check
composition of embeddings. Try the same rule in two and four spacetime
dimensions and a two-chart example. A theory requiring global hyperbolicity
must check that premise. Pointwise products of singular fields require
their own prescription. See [Brunetti, Fredenhagen and Verch](https://arxiv.org/abs/math-ph/0112041)
and [Brunetti and Fredenhagen](https://arxiv.org/abs/math-ph/9903028).

### Gauge theory

Give a transporter along a path from $x$ to $y$ the source and target
fibers in a chosen representation. Under a change of local frame use
$U_{yx}\mapsto g_y U_{yx}g_x^{-1}$. In $U_{zy}U_{yx}$ the two factors at
$y$ cancel. The trace around a closed loop is invariant. An open line
keeps its endpoint transformation law. Reject incompatible fibers even
if their dimensions match. See [Makeenko's Wilson loop lectures](https://arxiv.org/abs/0906.4487).

Keep the field algebra, gauge-invariant observables and physical states
distinct. An equivalence under gauge transformations requires a specified
quotient or an invariant observable. A region label alone cannot license
`ptrace`. Require an explicit factorization or a specified prescription
for the boundary, as illustrated by [Donnelly](https://arxiv.org/abs/1406.7304).

### Topological field theory

Use an oriented $d$-dimensional bordism with incoming and outgoing
$(d-1)$-dimensional boundaries. Retain boundary order, orientations,
decorations and the gluing identification. For a chosen theory $Z$,
check that gluing gives composition and disjoint union gives its monoidal
product. A cylinder acts as the identity. An incompatible boundary fails.
Two bordisms can have identical boundaries and different topology, so
endpoint equality cannot identify them. Start with surfaces and circles,
without a metric or Hamiltonian. See [Atiyah's axioms](https://math.berkeley.edu/~gbeiner/texts/TQFT.pdf).

### Conformal field theory

Use a four-point correlator of scalar primaries in a Euclidean CFT.
Keep insertion positions, scaling dimensions, representation labels and
background distinct. An OPE request specifies a pair of insertions,
channel, region of validity and optional truncation. Changing channels
requires crossing data or leaves an explicit relation. A truncated series
cannot replace an exact product in equality or hashing. Test a permitted
expansion and an unproved convergence region. Keep two-dimensional
chiral structure optional. See [Pappadopulo et al. on OPE convergence](https://arxiv.org/abs/1208.6449).

## Delivery order

Each phase should leave the package usable. Keep the field theory examples
as tests of the interface until their mathematics is implemented.

| Phase | Work | Completion check |
| --- | --- | --- |
| 0. Record behavior | Instrument construction, interpretation, composition and evaluation separately. Save public results, conditions, display and timings. Add a test formalism for an ordered product of two local observables before changing the shared interface. | Reproduce the coupler transition, Bell reduction, unknown overlap and a restricted operator. Explicit realization is a positive control. The test formalism loads without canonical mechanics. |
| 1. Introduce the atom boundary | Route canonical consumers through accessors for labels, signatures, roles and restrictions. Centralize conversion in [realization](../../src/quantum/formalisms/canonical/realization.jl) and the explicit import path. | Existing leaves still work. Tests compare semantics and explicit realizations instead of assuming the internal type of `only(ψ.arguments)`. |
| 2. Migrate canonical leaves | Start with declared basis kets and ladder actions. Then migrate general states, operators, parameterized families, identities and typed zeros. | The timed transition, including all four state calls with an existing `H5`, constructs zero core maps. Check basis identity, powers, subsystem labels, hashes, reusable overrides and round trips. |
| 3. Remove implicit realization | Replace remaining checks in [local simplification](../../src/quantum/formalisms/canonical/simplification/local.jl), joint actions, [rule validation](../../src/quantum/formalisms/canonical/simplification/rules.jl), transformations, properties, traces and display. | Trap backend calls in ordinary operations. Compare supported cases with independent matrices and explicit maps. Verify guarded and unresolved cases preserve evidence. |
| 4. Extend the test formalism | Exercise support, parity and embedding facts. Add a separate gluing example. | Unknown separation preserves order, spacelike separated odd fields exchange with the declared sign, and gluing retains its identification. Reject implicit mixing of formalisms. |
| 5. Grow the mathematics | Implement the first field theory example alongside the geometry it needs. Add gauge transport, bordism and OPE examples independently. | Each example has a positive check, a missing-hypothesis check and a short notebook. Promote a helper to shared code only when two implementations agree on its meaning. |

Run the [isolation tests](../../test/quantum/expressions/shared.jl), full
suite, method ambiguity checks and [benchmarks](../../benchmark/) at each
migration stage. Compare warm allocations and time separately from first
compilation. A fast numerical answer alone cannot establish that a path
stayed outside the formal backend.

### Phases 0–2 completed

Run the [instrumented benchmark](../../benchmark/expression_runtime.jl)
from the project root.

```sh
julia --startup-file=no --project=. -O0 benchmark/expression_runtime.jl --require-zero
```

The benchmark instruments a temporary source copy. It checks each counter
against explicit operations and requires all five counts to vanish for
ordinary state and operator construction and for the full transition
with an existing `H5`. The constructor check includes a parameterized
operator, `A^0` and a zero ket. This sample went from ten formal maps
to zero. The old transition calculation built 12
maps for the four input states and five for the ladder actions. The new
calculation builds zero and returns the same $\sqrt{8 E_{Cc} E_{Jc}}-E_{Cc}$.
The Bell reduction and its matrix also ran without backend calls.

As a separate check, the [original notebook](../../demos/two_qubit_one_coupler.ipynb)
ran with default optimization on Julia 1.13.2. These are medians of
seven warm runs with zero measured compilation time. The main change
is where the work happens. Timings this close can vary between runs.

| Coupler transition | Before phase 2 | After phase 2 |
| --- | ---: | ---: |
| Simplify an existing expression | 3.575 ms, 2,461,472 bytes | 3.590 ms, 2,455,856 bytes |
| Construct the four states and simplify | 4.175 ms, 2,764,672 bytes | 3.937 ms, 2,755,888 bytes |

### Phase 3 — Expression-level checks

The [canonical runtime](../../src/quantum/formalisms/canonical/runtime.jl)
uses the ordered factors, boundary pairings, declarations and scoped
facts to check a calculation. For example, a restricted operator acting
on a ket needs evidence that its vector belongs to the operator's domain.
An unresolved condition stays with the action. An assumption can discharge
it for one calculation. A contradiction raises an error.

The expanded benchmark counts construction, interpretation, composition,
evaluation and generation separately. The following counts compare the
same samples before and after phase 3. The restricted sample now includes
constructing the expression and checking conditions before and after
simplification. The Bell algebra includes Pauli commutator rules.

| Sample | Map constructions before | Map constructions after |
| --- | ---: | ---: |
| Unknown overlap | 30 | 0 |
| Restricted operator and condition checks | 16 | 0 |
| Scoped rewrite with and without its premise | 22 | 0 |
| Generator rotation | 46 | 0 |
| Bell expectation | 735 | 0 |
| Bell reduction and matrix, measured separately | 325 and 4,028 | 0 and 0 |
| Held partial trace | 4 | 0 |
| Single-system probability and display | 3,647 | 0 |

The other four counters also stayed at zero for these samples. Explicit
realization and measurement evidence exercise the counters independently.
The rotation is checked against a numerical matrix exponential. Tests
compare restricted inputs and operator guarantees with explicit maps.

For a single-system measurement, inspecting a formal field such as
`.map`, `.scalar` or `.relations` realizes the evidence once. Use
`NamedTuple(result)` to request the whole record. Joint measurement
keeps its existing result. Direct map evaluation, extracting a formal
vector, diagrams, explicit imports and declaration checks can still use
core. The probe checks representative paths and should grow with the API.

**Phases 4 and 5 are deferred.** Keep the existing isolated formalism
test as a regression check on the shared expression layer.
