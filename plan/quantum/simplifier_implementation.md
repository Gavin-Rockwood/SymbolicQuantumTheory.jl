# Canonical simplifier implementation plan

**Status** · Stages 0–5 are complete. The scheduler checks
[scoped rules](#stage-4-implementation) and shares contraction with
traces. See the [final measurements and limits](#stage-5-verification). The
[implementation record](#implementation-record) tracks the comparison
with the shared contraction for open and closed results. The
[review](simplifier_rebuild.md) records the failures, reproducers and
original measurements.

**First delivery** · Stages 0–2 make both review examples simplify
in one call. [Stage 3](#stage-3-contract-before-expansion) changes how
the same local contractions visit products of sums. Its baseline is the
completed scheduler, including the original branch traversal.

| Stage | Deliverable | Decision before proceeding |
| --- | --- | --- |
| [0](#stage-0-establish-the-reference) | Reference cases and measurements | Which results must stay identical and which are verified defects? |
| [1](#stage-1-share-context-and-validation) | Shared context and acceptance checks | Do bindings, guards and step limits survive reuse? |
| [2](#stage-2-schedule-all-affected-work) | Scheduler using the existing contraction | Does one call handle held functions and ordering corrections? |
| [3](#stage-3-contract-before-expansion) | Factored traversal and stable collection | Does work scale with independent systems while preserving correlations? |
| [4](#stage-4-migrate-specialized-rules-and-callers) | Scoped rules, traces and [dependent features](#consumer-checklist) | Does each feature still honor its mathematical conditions? |
| [5](#stage-5-retire-the-previous-implementation) | Removal of superseded paths | Does the [final verification](#verification) pass on a clean load? |

[Design](#how-the-engine-works) · [Assignments](#assignments)

## What success looks like

For an overlap `c = simplify(u' * v)`, the same reduction should leave
the following results wherever that overlap occurs.

| Input | Expected result |
| --- | --- |
| `u' * v` | `c` |
| `x * u' * v` | `c * x` |
| `u' * v * y'` | `c * y'` |
| `x * u' * v * y'` | `c * x * y'` |

Take `u` and `v` to be basis states with a known overlap, possibly weighted,
and `x` and `y` to be compatible kets. Repeat with `u' * A * v` in the
middle. If the coefficient vanishes, each open result keeps its own input
and output spaces. If the overlap is unknown, leave it symbolic and
simplify the parts that can be proved independently.

The same engine should also handle a product such as `B * A * D` with
no states. It can use a declared product or ordering law. It must never
invent a basis to do so.

### Compatibility contract

- Keep both `simplify` overloads, the shared Symbolics function binding,
  current `max_steps` behavior, and the scalar return convention. Keep
  the public immutable, associative `QExpr` representation. No public
  strategy flag, persistent cache or new dependency is needed.
- Keep the [quantum execution contract](formalisms.md#quantum-execution-contract).
  Use prepared declarations, expression metadata and caller facts.
  No implicit map construction, interpretation, evaluation or generation.
  Keep the algorithm in the canonical formalism.
- Preserve written order on each system. Independent systems may be
  grouped internally. Indexed modes of one many-body algebra share a
  system, including modes with different site labels. Respect fermion
  signs and parametric rules. Introduce no global order on tensor factors.
- Preserve domain and codomain, pairings, restricted paths, pending
  conditions, algebra bindings and guaranteed properties. Keep exact
  scalars exact. An unknown equality is never evidence of orthogonality.
- Preserve held sums, powers and functions unless an admitted law
  resolves them. Keep explicit `expand`, `order_operators`, `rewrite`,
  `substitute`, Taylor expansion, basis enumeration and `numerical`
  under their existing APIs and limits.
- Require convergence under repeated `simplify` with unchanged facts
  for successful, fully processed cases. Detect actual rewrite cycles.
  Arbitrary contradictory user laws need not have a unique normal form.

## How the engine works

### One context per call

The following names describe private interfaces. Paths below are relative
to [the canonical formalism](../../src/quantum/formalisms/canonical/).

| Component | Inputs and result | Owner |
| --- | --- | --- |
| `SimplificationContext` | Merged bindings, active relations, remaining logical steps, scratch buffers, optional counters and caches. Construct once at the public boundary. | `simplification/context.jl` |
| `summarize` | An expression and its scope give ordered support, exposed boundaries, restricted paths and unresolved conditions. Compute expensive fields only when requested. | `simplification/context.jl`, using `endpoints.jl` |
| `propose` | One node or ordered span gives a candidate replacement, rule identity, evidence, affected range and logical step cost. An unavailable rule makes no change. | `simplification/rules.jl` and feature modules |
| `accept` | Check premises and invariants for the replacement in its enclosing path. Return an accepted change or decline with the original state intact. | `simplification/validation.jl` |
| `reduce_expression` | Visit pending work in deterministic order, commit changes, and return a stable expression or proved scalar. | `simplification/scheduler.jl` |
| `contract` | Reduce a connected product using the same rule providers. Yield weighted ordered residual factors and their evidence. | `simplification/contraction.jl` and `basis_actions.jl` |
| `assemble_contraction` | Collect equivalent residuals, reconstruct the first written order and preserve support when terms vanish. | `simplification/contraction_assembly.jl` |

Keep **support** distinct from **open endpoints**. An inner product has
no open endpoints and still consults a particular system's pairing.
Use exact declaration identity and the active scope for evidence caches.
For example, two oscillators on the same space can have different
coefficients for the same printed eigenrule. The existing
`JointReductionKey` is a starting point for exact keys. A key used to
collect equivalent terms is too weak for reusing proofs.

Use a compact context for ordinary calls. Allocate dictionaries and
branch buffers on demand. Keep scopes immutable. If a nested operation
changes facts, give it distinct evidence caches and the same remaining
step counter. Never retain a caller's assumptions beyond its call.

### Rule scheduling

Use a stack of pending visits with a node, parent position, phase and
revision. Nodes refer to private working data. Rebuild a flat immutable
`QExpr` when a rule needs it or when returning a result. Defer rebuilding
ancestors until the affected child stabilizes. Replacing a span invalidates
queued offsets on that revision. Recompute candidates touching the new
span, including any overlapping match that begins before it.

| Priority | Try at the current node | Reason |
| --- | --- | --- |
| 1 | Exact whole matches, complete resolutions and declared commutators, including admissible spans | Preserve the original structure needed to recognize a law. |
| 2 | Declared composite eigenactions, basis actions, justified dual actions, operator functions on eigenstates and exact conjugations | An action can consume a product before ordering destroys the match. |
| 3 | Reduce eligible children and connected products, including overlaps and remaining independent factors | A held child blocks only matches that require its value. |
| 4 | Identities, scoped scalar reductions, Gram factors, safe zeros, numeric weights and declared product rules | Preserve existing action-before-product behavior. |
| 5 | One declared ordering exchange and its corrections, then collection of stable contributions | Generated terms need all earlier rules again. |

Preserve the existing whole-match precedence within a rule family, the
rightmost action search, declaration order for ties, and the existing
priority of certified formal-adjoint actions. Do not globally sort rules
by width. Characterize conflicting matches in stage 0 before moving them.
On a successful edit, restart at the highest applicable priority in the
affected region and revisit the parent. A blocked span leaves other spans
eligible. A visit with no changes eventually retires from the queue.

For the [ordering example](simplifier_rebuild.md#2-ordering-can-expose-rules-that-never-run),
the exchange of `B * A` creates `A * B * D` and `C * D`. Schedule both
products. The second reduces to `E`, giving `A * B * D + E`. For
`cos(A) + X * X`, keep `cos(A)` intact and reduce the other child.
Calling `simplify` on the complete expression again must do no work
beyond establishing stability.

### Validation, termination and costs

1. Check the matched form and premises against the actual bindings. Use
   prevalidated evidence only where its hypotheses still hold. A
   declared action on a state can justify that application even when the
   full adjoint is unbounded. It cannot justify moving the adjoint through
   an arbitrary operator.
2. Validate the replacement in the completed path. Preserve the original
   endpoints and pairing, requirements on restricted paths, pending
   conditions and guarantees. A declared typed zero keeps its endpoints.
   Orthogonality cannot remove an unresolved denominator condition.
   Respect the explicit fact-transfer policy of `rewrite` separately.
3. Only commit a change after validation and a budget check. Count the
   existing logical operations even if performed together or cached.
   A failed speculative reduction spends no logical steps. Avoid charging
   nested actions again on commit. Record the cost with every cached
   reduction. Preserve the public error types for invalid expressions,
   step limits, expansion limits and cycles.
4. Bound search separately. Avoid allocating a product of branch counts.
   Check a bound by division before multiplication. If a speculative
   strategy exceeds its work allowance, abandon its scratch data and
   continue on the original factored input with other admissible rules.
   Do not immediately retry the same expansion through another pass.
   Explicit expansion or a required rewrite that exceeds its documented
   limit must still raise its existing error.
5. Track repeated accepted states along one rewrite chain, including
   order corrections and parent rewrites. Compare the exact form and
   scope after a hash hit. Two identical siblings or a cache hit in an
   independent branch are not cycles. Include the contributing rules
   and affected product in the diagnostic. Use the step limit as the
   backstop for a chain of distinct growing expressions.

### Factored contraction

For a product, associate each indivisible factor with the systems it
touches. Use an index from system to component and merge components when
a factor touches more than one. Ignore proven scalar weights in this
grouping while retaining their conditions. Keep original factor positions.
A nested sum initially connects the union of its support. Operator sums
can have implicit spectator identities. Ket sums must have matching
boundaries. Validate each branch with its surrounding factors.

1. Reduce disjoint components independently. Reuse `contract_local_word`
   for ordered actions and overlaps. Resolve eligibility from the actual
   factors, declarations and premises. A commutator is irrelevant to a
   bare overlap. Keep a residual operator if it has no applicable action.
2. Keep sums factored if they can remain residuals. If linearity is needed
   to contract a sum, visit one alternative at a time, attach its context,
   and recompute connectivity inside that branch. Preserve the correlation
   of factors chosen by the same summand. Avoid enumerating independent
   products of alternatives.
3. Accumulate closed contributions directly. Collect open contributions
   by stable keys preserving within-system order and evidence. Use the
   first occurrence for reconstruction. Keep a multi-system spectator
   intact. If a coefficient vanishes, retain any otherwise lost boundaries
   and unresolved domain requirements. Widen exact arithmetic as needed
   and reuse `basis_literal` when a result needs an immutable leaf.
4. Reassemble independent outputs in their original positions. Revisit
   newly adjacent spans. If no reduction took place, keep the original
   factored node. There is no special case for a leading bra, a particular
   basis, a fixed system count or a notebook.

Two tests distinguish factorization from incorrect separation. Let
`a0,a1` and `b0,b1` be orthonormal pairs on independent systems.

| Input | Expected behavior |
| --- | --- |
| `(a0 * b1)' * (a0 + a1) * (b0 + b1)` | Two independent inner products, giving one. |
| `(a0 * b1)' * (a0 * b0 + a1 * b1)` | Two correlated alternatives, both zero. No cross term may appear. |
| `a0' * (a0 * b0 + a1 * b1)` | Only `b0` survives. |
| `a0' * (a0 + a0) * (B + C)` | Keep the factor `B + C` on disjoint systems, with coefficient two. |

For k independent two-term sums projected onto a product state, target
at most 2k local alternative evaluations and no global branch array.
An entangled sum can genuinely require many outputs. Measure that case
against its actual output size.

## Implementation sequence

Each numbered item below is a reviewable change. Complete the exit
checks before switching its callers. Keep all temporary comparisons in
tests or benchmarks. No production call evaluates the same input twice.

### Stage 0. Establish the reference

**Starting point** · Use the current shared contraction, including the
working-tree changes, as the baseline. The historical 12-second cell is
useful context but too slow to serve as the acceptance target.

- [x] **0.1 Reference cases.** Add `test/quantum/canonical/simplification/`
  with `runtests.jl`, `reference.jl` and `invariants.jl`. Include it once
  from [the package suite](../../test/runtests.jl). Build case constructors
  that accept a reducer so the same inputs exercise the current and
  candidate engines. Compare scalar type and exact value, written order
  where promised, endpoints, pairings, bindings, pending conditions and
  errors. Never use rendered strings as the equivalence check.
- [x] **0.2 Expected corrections.** Put the two examples in the review
  into `scheduling.jl`. Include both operand orders, sums and adjacent
  products, `sin`, `cos`, `exp`, symbolic powers and the integer-power
  control. Test ordering that introduces a new product in the swapped
  term and in its correction. Record the desired results separately
  from preservation cases. Both defects now have passing regression tests.
- [x] **0.3 Independent checks.** Build exact small qubit matrices directly
  with Julia arrays, using a fixed tensor order. Include complex weights,
  nonorthogonal bases, dyads, Bell states, and cancellation. Compare
  oscillator actions against occupation formulas. Check indexed fermion
  signs separately. Do not use the candidate simplifier to compute the
  expected answer.
- [x] **0.4 Measurements.** Add `benchmark/simplifier_scaling.jl` for
  products of independent sums, correlated sums, repeated versus distinct
  local products, long sums, and the unrelated-fact probe. Keep input
  construction and printing outside timed regions. Capture the 28
  unrounded amplitude values from the existing benchmark as the reference.
  Record the checkout or exact source snapshot, Julia version, project,
  flags, sample counts, median time, compilation and allocated bytes.

**Exit** · Run the existing suite and probes before source changes.
The previous run passed 6,128 tests. Treat that number as provenance,
not a target count. Explain every difference and classify it as a
preservation case, a known defect or an unresolved question.

### Stage 1. Share context and validation

**Depends on** · 0.1–0.4.

- [x] **1.1 Context.** Introduce `context.jl` and update
  [canonical.jl](../../src/quantum/formalisms/canonical/canonical.jl).
  Define types before files with signatures that use them. Move the
  exact key and domain-cache helpers out of `joint.jl`. Reuse
  `new_basis_cache`, `algebra_step_budget` and the existing endpoint
  functions. Keep adapters for existing internal callers.
- [x] **1.2 Evidence.** Introduce `validation.jl`. Inventory the
  predicates in `accepted_replacement`, `checked_joint_replacement`,
  `checked_symbolic_basis_replacement`, `checked_ordering_exchange`
  and `checked_formal_operator_replacement`. For each, record which
  facts the producer proves and which need checking in context. First
  route existing behavior through named checks, then remove duplicates
  only after differential tests. A weaker common predicate is unsafe.
- [x] **1.3 Budget and counters.** Add test-only observation of visited
  nodes, proposals, accepted edits, logical cost, cache hits, branch
  count and peak pending branches. Default calls must not build event
  records. Add transaction tests for rejection, nested work, repeated
  cached actions, and sibling independence.
- [x] **1.4 Integration.** Construct the context once at the public
  boundary. Thread it through existing local and
  joint entry points without altering the scheduling order. Ensure
  typed zeros, exact scalars and domain checks are identical with a
  cold cache and with repeated local expressions.

**Exit** · All preservation cases pass. Alternate the two gain bindings
in [algebra simplification](../../test/quantum/canonical/algebra_simplification.jl)
and contradictory overlap facts across separate calls. Two flips must
still succeed at two steps and fail at one. The repeated joint action
must still succeed at six and fail at five. A held function with no
work succeeds at zero. A reducible coefficient at zero still throws.

### Stage 2. Schedule all affected work

**Depends on** · Stage 1. This is the first behavioral milestone.

- [x] **2.1 Queue.** Add `scheduler.jl`. Implement whole-node visits,
  ordered span visits, child invalidation, parent reconstruction and
  cycle detection. Separate finding a candidate at one position from
  walking the tree in `quantum_rule_step`, `quantum_span_step` and
  `quantum_coefficient_step`. Reuse the existing rule dispatch and
  prepared matches. Test edits that change arity and neighboring matches.
- [x] **2.2 Functions.** Expose a single eligible transformation from
  `operator_functions/actions.jl`. Keep exact zero, eigenstate and
  exponential conjugation rules. Remove the whole-expression early
  return for a surviving function on the new path. Respect held powers
  and barriers to moving noncommuting factors. Add the first review
  reproducer to the passing tests.
- [x] **2.3 Ordering.** Extract a single admissible exchange from
  `transformations/ordering.jl`, using its current law lookup, correction
  terms, identities, guard checks and limits. Share it with explicit
  ordering. Enqueue each changed product in the simplifier. Keep explicit
  ordering's separate traversal, optional order, trace records and
  unresolved inversions. Remove the second expected-failure marker.
- [x] **2.4 Integration.** Register the current `contract_quantum_expression`
  as a reduction provider. Normalize its return into an accepted change
  with logical cost. Keep the current factored input until a proposal
  succeeds. Adapt unmigrated rules as bounded local operations. Never
  invoke the old public `simplify` from a queued candidate. In tests,
  run the new entry alongside the reference before switching public
  calls to the scheduler.
- [x] **2.5 Switch.** Route both public overloads through the scheduler
  after parity. Remove the unconditional final ordering pass on that
  path. Keep explicit `order_bound_operators` available to parameter
  extraction. Update [the short example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb)
  with one held function and one ordering correction.

**Exit** · Both defects resolve in one call. Repeating the call leaves
the result unchanged. Include a three-link chain and a cross-rule cycle.
Verify the cycle diagnostics and the existing explicit ordering traces.
Run the package suite, zero-map probe and all five baseline benchmarks.
Review measured changes before changing contraction traversal.

### Stage 3. Contract before expansion

**Depends on** · Stage 2. Keep the local action and overlap formulas
fixed while changing traversal.

- [x] **3.1 Components.** Add the component traversal in `contraction.jl`.
  Reuse the existing system support, with a single ordered list of
  original positions per component. Validate disjoint, overlapping and
  interleaved products, identical system labels with distinct bindings,
  and joint operator sums with implicit identities.
- [x] **3.2 Streaming.** Feed one connected branch at a time into
  `contract_local_word`. Replace Cartesian-product construction in
  `contraction_terms` for ordinary simplification. Track actual work and
  branch bounds. Retain compatibility for trace callers until 4.3.
  Eliminate fallback distribution that repeats an exhausted attempt.
- [x] **3.3 Results.** Consolidate `quantum_collect_kets`,
  `joint_collect_sum` and `collect_contraction_terms` around one stable
  weighted accumulator. Retain separate key semantics for explicit
  ordered collection and disjoint-system equivalence. Preserve the
  existing scalar normalization and explicit negative weights. Check
  exact rationals larger than machine integers, multi-system spectators,
  cancellation, and a vanishing branch with a still-pending condition.
- [x] **3.4 Replace.** Run closed, partially open and fully open cases
  through the same traversal. Migrate tests that currently reach
  `contract_quantum_expression` to the new internal operation or its
  counters. Remove the superseded distribution and pairwise collection
  paths once every caller has moved.

**Exit** · Exercise the four output shapes with complex amplitudes,
held and automatic adjoints, sums on both sides and all permutations of
three independent modes. For k = 1, 2, 4, 8 and 16, check branch counters
on projected independent sums. Compare correlated examples to independent
matrix calculations for small k. Reject hidden exponential allocation,
including when a single overlap remains unknown.

### Stage 4. Migrate specialized rules and callers

**Depends on** · Stage 3 for the remaining consumers. Scope and action
tests can be prepared alongside stage 2.

- [x] **4.1 Scoped actions.** Replace global eligibility checks with
  local premise checks for basis actions, overlaps and parameterized
  families. Preserve rule priority across custom overlaps, spectral
  evidence, deltas, identities and formal adjoints. A pending premise
  blocks the dependent reduction only. Include equal-valued degenerate
  eigenstates and incomplete families.
- [x] **4.2 Remaining reductions.** Move certified symbolic adjoint
  actions, formal operator products, dual bra actions and complete finite
  resolutions to the scheduler. Preserve `eigenvalue`, indexed sums,
  commutators and anticommutators. Check one algebra carrying several
  site labels and a tensor product of separate algebras. Keep bound
  index substitution capture-safe.
- [x] **4.3 Traces.** Move `direct_trace_terms`, `contract_trace_word`
  and retained-output assembly to the shared traversal where they
  perform contractions. Leave existence, cyclic movement, trace laws,
  retained dimensions and held sums to the trace implementation. Update
  nested `simplify_quantum` calls to share an active context. A public
  standalone trace still starts its own calculation.
- [x] **4.4 Consumers.** Finish the dependency checklist below. Verify
  that scope-sensitive helpers use the caller's facts. Remove any
  adapters whose last external caller has moved.

**Exit** · The unrelated positivity probe must use the same contraction
and branch count with or without that assumption. Adding relevant
evidence must still change an unresolved result when authorized.
Bell reductions, grouped coefficients, perturbative states, indexed
sums and trace existence checks pass without ordinary map operations.

### Stage 5. Retire the previous implementation

**Depends on** · Stages 0–4 and all consumer checks.

- [x] **5.1 Remove old control flow.** Stage 4 retired the separate
  local, joint and symbolic basis loops with their last callers.
  Check remaining helper references and remove redundant early distribution,
  duplicate traversal and the temporary reference runner. Move useful
  helpers before deleting files. Keep independent numerical checks and
  deterministic work-count tests.
- [x] **5.2 Audit.** Search source, tests, benchmarks and plans for old
  entry points. Check method ambiguities, both Symbolics import orders,
  clean loading without notebook extensions and formalism isolation.
  Compare final allocations with the captured baseline and explain
  repeatable regressions. Optimize shared data structures first.
- [x] **5.3 Document.** Record final numbers and supported limitations in
  the review. Update the source inventory, handoff, short examples and
  Usage Guide after semantics stabilize. Preserve the pedagogical path
  from a single qubit to the coupled device. Remove migration terminology
  from the user guide.

**Exit** · One public route, one scheduler, one contraction traversal,
no production comparison switch, no known failure markers from stage 0,
and the full verification record below.

## Consumer checklist

Check off each row in the implementation record before retiring the
corresponding helper. The feature modules retain their domain decisions.

| Existing callers | Migration and required check |
| --- | --- |
| [Endpoint calculations](../../src/quantum/formalisms/canonical/endpoints.jl), [realization](../../src/quantum/formalisms/canonical/realization.jl), joint property checks | Preserve the index-based `joint_word_groups` contract, including scalar indices and the absence of a grouping for indivisible multi-system factors. Keep grouping independent of simplification. Run joint endpoint and explicit map-generation tests. |
| [Perturbation actions](../../src/quantum/formalisms/canonical/transformations/perturbation_actions.jl) | Keep `contraction_words!` or migrate `perturbation_words` to an equivalent ordered grouping primitive. Preserve the requested system order and empty spectator slots. Recheck degenerate blocks and the V2 amplitudes. |
| [Parameter extraction](../../src/quantum/formalisms/canonical/transformations/parameterize.jl), [ordering](../../src/quantum/formalisms/canonical/transformations/ordering.jl) | Share exchange rules while preserving explicit order and coefficient-table semantics. Compare interleaved oscillator products, the nine bare parameters, three effective parameters and substitution history. |
| [Trace](../../src/quantum/formalisms/canonical/representations/trace.jl), [partial trace](../../src/quantum/formalisms/canonical/representations/partial_trace.jl), [statistics](../../src/quantum/formalisms/canonical/states/statistics.jl) | Check callers of `contract_quantum_trace` and retained reductions. Preserve declared trace precedence, unknown and divergent cases, retained space labels, density matrices and purity. |
| [Measurements](../../src/quantum/formalisms/canonical/measurements.jl), [matrix elements](../../src/quantum/formalisms/canonical/representations/operator_matrices.jl) | Keep `squared_norm` and `expectation` as thin wrappers. Compare a matrix element with its explicit product, including a complex bra coefficient, a partial result and a dimension mismatch. |
| [Operator functions](../../src/quantum/formalisms/canonical/operator_functions/actions.jl), [frames](../../src/quantum/formalisms/canonical/transformations/frames.jl) | Keep eigenvalue lookup shared with eigenstates. Preserve exact scalar results and held functions. Exercise finite conjugation, rotating frames, SW and RWA. Audit deliberate simplify–collect–simplify sequences before removing any call. |
| [Explicit rewrites](../../src/quantum/formalisms/canonical/transformations/rewriting.jl), [expansion](../../src/quantum/formalisms/canonical/transformations/expansion.jl) | Keep explicit transfer of facts, substitution across spaces, `max_terms`, exact ordered selection and wildcard matching independent of the simplifier's grouping keys. |

## Assignments

Sol agents own all coding, including tests and benchmarks. The coordinator
reviews the mathematical contracts, compares results and keeps the
implementation record. Use the following ownership when coding starts.

| Track | Work | Start condition |
| --- | --- | --- |
| Sol A · integration | Context, validation, scheduler, entry points, include order, removal of old control flow | After the reference cases are recorded |
| Sol B · rules and contraction | Rule providers, functions, exchange primitive, component traversal, assembly and consumers | Extract rule providers once the candidate interface is stable. Change traversal after stage 2. |
| Sol C · verification | Test fixtures, numerical oracles, counters in the harness, benchmark scripts, notebook replay and example updates | Start with stage 0 and continue at every exit check |

Sol A owns changes to shared includes and the context's counter hooks.
Sol C owns `test/runtests.jl`. Agree on signatures before parallel edits.
The owner of a helper migrates its callers in the same change or leaves
a tested temporary adapter with a named removal stage.

**Recovery.** Keep each stage independently reviewable. If a comparison
fails, reduce it to a permanent fixture and correct the rule or scheduling
decision. Keep callers on the last passing implementation until corrected.
After a switch, undo only the affected migration change if necessary.
Avoid a permanent legacy fallback or a special case for a failing example.

## Verification

Run from the project root in a fresh Julia process. Use the same project,
Julia version and optimization level on both sides of each comparison.

```sh
julia --startup-file=no --project=. test/runtests.jl
julia --startup-file=no --project=. -O0 benchmark/expression_runtime.jl --require-zero
julia --startup-file=no --project=. benchmark/dressed_amplitudes.jl 7
julia --startup-file=no --project=. benchmark/joint_fock.jl
julia --startup-file=no --project=. benchmark/joint_measurement.jl
julia --startup-file=no --project=. benchmark/bell_reduction.jl
julia --startup-file=no --project=. -O0 benchmark/simplifier_scaling.jl 5
julia --startup-file=no --project=. -O0 benchmark/trace_scaling.jl 5
```

Record warm medians after one untimed call, using the same number of
samples per case across revisions. Repeat a suspected regression in
isolation. Track time, compilation, allocated bytes, visits, local
alternatives and peak pending branches separately. Use deterministic
counts in tests. Machine-dependent timings belong in the comparison report.

| Check | What must be demonstrated |
| --- | --- |
| Mathematical correctness | Exact equality for exact coefficients, independent finite checks, preserved guards and endpoints, and identical errors for invalid requests. For floating results, record the tolerance and justify any change in evaluation order. |
| Stability | Both known defects, their reversed forms and longer chains resolve in one call. Cyclic rules fail predictably. Cached and uncached runs agree at each tested step limit. |
| Scale | Independent projections meet the linear branch target. Distinct-term collection uses a single grouping pass. Correlated sums have no spurious terms. Pure operator polynomials stay factored unless a law requires a correction. |
| Warm cost | Compare with the [shared-contraction measurements](simplifier_rebuild.md#3-equivalent-contractions-used-to-take-different-routes), including 12.16 ms and 9.28 MB for the 28 amplitudes. Investigate repeatable increases against the fresh stage 0 baseline. Aim to recover the small-input allocation overhead without adding another evaluator. |
| Formal separation | The positive control registers backend calls. Every ordinary calculation in `expression_runtime.jl` records zero construction, interpretation, composition, evaluation and generation calls. |
| Notebook use | In clean kernels replay [simplification](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb), [Bell reduction](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bell_reduction.ipynb), [perturbation](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/perturbation.ipynb) and the [V2 device](../../demos/two_qubit_one_coupler_v2.ipynb). Compare all 28 raw amplitudes before rounding. Record top-level compilation separately from rendering and steady-state computation. |

At each exit append the revision or snapshot, commands, results,
unexplained differences, retired helpers and remaining adapters to this
document. The final review should identify any behavior change beyond
the two documented corrections before release.

## Implementation record

### Reference snapshot

The baseline includes the uncommitted shared contraction on top of
`d9ae6cc`. Its source fingerprint is
`8f18ee4c325458250a5a3e007b2490e872710fee77dd8a4ac30eb64e88b6559e`.
This is the SHA-256 of the sorted source manifest produced from the
project root by `find src -type f -name '*.jl' | sort | xargs shasum -a 256`.
The original source, tests, examples, project and manifest were copied
before the scheduler switch so reference and candidate calculations
could run in separate Julia processes.

Measurements use Julia 1.13.2, the project environment,
`--startup-file=no --compiled-modules=existing` and an untimed warmup.
The dressed-state calculation uses default optimization and seven
samples. The Bell and Fock scripts use `-O0` and three samples per case.
Times are medians in milliseconds. Compare allocated bytes as well as
time because the short runs are sensitive to system load.

### Reference and context checks

The original suite passed 6,128 checks on the snapshot and again after
extracting the context and validation helpers. Both runs used `-O0`.
The 167 initial preservation checks in the new
[simplification suite](../../test/quantum/canonical/simplification/runtests.jl)
also passed in both environments. These cover exact matrix and occupation
calculations, endpoints and conditions, declaration priority, changes of
bindings and logical step limits. Two further checks on the reference
cover bra actions with an explicit adjoint under additional facts.
The scheduling cases are separate.
The original implementation left the reducible word next to a held
function untouched and stopped before applying product rules to an
ordering correction.

### Validation responsibilities

The checks in `simplification/validation.jl` retain their original
requirements while sharing a source location.

| Check | What the caller supplies | What the check still establishes |
| --- | --- | --- |
| `accepted_replacement` | A proposed rewrite and explicit fact-transfer policy | Matching boundaries, linearity and restricted paths, matching domain requirements, preservation of guarantees unless a permitted transfer applies |
| `checked_joint_replacement` | An already checked local reduction in a joint context | A changed result with the same endpoints and pending conditions |
| `checked_symbolic_basis_replacement` | A licensed action on the declared state, with the action's own domain checks | A changed result with the same endpoints. This check alone cannot authorize an arbitrary replacement. |
| `checked_formal_operator_replacement` | The bound algebra and a formal operator word | A declared replacement with matching endpoints and formal domain requirements |
| `checked_ordering_exchange` | An admissible ordering law | Matching endpoints for a proved total exchange, the formal checks for declared adjoints, or the general replacement checks otherwise |

### Public scheduler

Both `simplify` overloads share one stack of visits. A visit keeps its
stable child prefix, the budget on entry and the accepted edits along
its current path. Changing a product restarts matching on that product.
Rebuilding a parent checks the enclosing path before retaining the
child's cost. A repeated state along an active rewrite path reports the
rules involved. Identical sibling actions remain independent.

The scheduler tries the shared contraction as a provider of declared
actions. It checks the admissibility of each local word before doing
the general action search. The logical cost counts actions and supporting
rewrites even on a cache hit. The separate work counter limits speculative
search. A support-size check rejects impossible whole-rule matches before
comparing multi-system words. This matters for the H5 transition, where
a single-system commutator and a three-system difference are both sums
of two terms.

The [short example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb) shows
both changes. The unknown cosine stays in place while the adjacent
involution reduces. Ordering `B*A*D` now revisits both `A*B*D` and
`C*D`, applying the declared `C*D => E` in the same call. Explicit
`order_operators` shares the exchange logic and keeps its own trace.

The comparison entry point has been removed. Internal callers in
`local.jl`, `scalar_contraction.jl` and `partial_trace.jl` still use
`simplify_quantum` and its feature-specific walkers. Migrate these
callers in stage 4 before removing the adapters in stage 5. At the end
of stage 2, six two-term factors still produced 64 alternatives even
when projecting onto a single product state.

### Coefficients and the V2 procedure

The [device notebook](../../demos/two_qubit_one_coupler_v2.ipynb) provided
an extra check. Its procedure extracts a compact `g12` from the Duffing
Hamiltonian. The independent calculation first extracts the coefficient
of `q1.N * q2.N`, which can expand the numerator. Previously an unrelated
held cosine changed the order of scalar normalization, masking the
difference between the two routes.

The [positive-power simplifier](../../src/core/symbolic/radicals.jl)
now recognizes a directly written positive symbol shared by every term
in a numerator when a fractional ratio contributes its opposite exponent.
For example, with positive `x` and `y`, the common `x` in
`(x*a + x*b) / (x/y)^(1//4)` combines with its denominator power to
give `(a+b) * x^(3//4) * y^(1//4)`. The rule uses the existing positivity
proofs and introduces no expansion. The
[coefficient tests](../../test/quantum/canonical/simplification/invariants.jl)
compare the two forms with and without a held sibling, and check that
the same power combination remains unavailable with unknown signs.

### Cost of open products

The scaling benchmark uses three warm samples per case at `-O0`.
The first scheduler draft compared complete joint expressions against
ineligible rules and searched for actions before asking the contraction
provider. After pruning these checks, 32 repeated local products took
8.40 ms and 10.02 MB, down from about 41 ms and 67 MB in that draft.
A fresh process repeated the measurement at 7.63 ms and 10.02 MB.
The reference took 6.08 ms and 8.08 MB. Distinct
products had a similar cost. In both cases one accepted contraction
left 98 visits, including a stability check on each residual product
and its factors. In stage 3, carry forward evidence of stable factors
from assembly when no later rule can apply. Check all open result types
and keep products that expose new matches eligible for scheduling.

### Verification of stages 0–2

The final source fingerprint using the same manifest procedure is
`cbe91352efa7625880e8b6f827e2bec527d482c7a60a11d0feaa2ac15d7432c6`.
The package suite passed **6,389 checks** at `-O0`, including 261 in
the new suite. The runtime probe with `--require-zero` passed. Only
the explicit realization and measurement-evidence controls recorded
formal backend calls.

| Warm calculation | Reference ms | Scheduler ms | Reference bytes | Scheduler bytes |
| --- | ---: | ---: | ---: | ---: |
| 28 amplitudes, entire calculation excluding display | 12.352 | 11.928 | 9,282,568 | 9,251,848 |
| Simplification of the 28 products | 10.311 | 10.239 | 7,814,544 | 7,783,824 |
| Four joint measurements | 1.111 | 1.033 | 492,072 | 493,720 |
| Joint flip | 0.076 | 0.126 | 47,440 | 79,936 |
| Bell reduction cell | 2.794 | 2.647 | 1,375,552 | 1,383,712 |
| Fock action | 1.651 | 1.962 | 1,146,504 | 1,551,864 |
| Fock matrix element | 0.500 | 0.592 | 402,600 | 402,536 |
| H5 coupler transition | 3.991 | 4.366 | 1,856,784 | 1,850,496 |

Use the commands under [verification](#verification) with the flags in
[reference snapshot](#reference-snapshot). The Bell and Fock measurements
used the three benchmark scripts together in separate modules in a fresh
Julia process. The seven-sample dressed calculation and the three-sample
scaling runs recorded zero warm compilation time. The two sets of seven
unrounded amplitude rows from `benchmark/dressed_amplitudes.jl` were
byte-for-byte equal. The SHA-256 of the last seven lines is
`57429bfd1cb2f44b7fbfe723d758a4bd6f1f4adb4b7a9071b8e5ebbd78acb6c7`.

Replayed the code cells of algebra simplification, Bell reduction,
perturbation and V2 in separate Julia processes. All 20 V2 code cells
passed, including the coupling, energy and leakage assertions. Checked
all 28 unrounded amplitudes with `isequal` on warmup, on each of three
repeats and after the last cell. The median top-level projection replay
at `-O0` took 36.47 ms, including 18.63 ms of compilation. These timings
exclude frontend rendering. LaTeX output was also checked separately.

### Stage 3 implementation

In the [independent and correlated projections](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb),
the bra selects level zero on the first system and level one on the
second. For independent sums the two overlaps can be computed separately.
For the correlated state `left0 * right0 + left1 * right1` neither
alternative matches. The result is zero even though both requested
levels occur somewhere in the sum.

[Traversal](../../src/quantum/formalisms/canonical/simplification/contraction.jl)
groups factors whose system sets overlap. It records their positions
in the original product. Within a connected group, it opens a sum
spanning the most systems first, then computes the groups again inside
each alternative. This order can separate previously connected factors
without changing the written order of operators. The same
[local word rules](../../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl)
apply to scalar, ket, bra and operator outputs. A component that cannot
reduce can remain in the result while others contract.

[Assembly](../../src/quantum/formalisms/canonical/simplification/contraction_assembly.jl)
adds closed contributions directly. For open terms the first occurrence
retains its written order. The collection key may group equivalent
independent factors without sorting the expression that the user sees.
The same accumulator collects local and joint sums, subject to their
own path checks. A coefficient on a sum that acts on a ket follows
the resulting contributions. A sum on disjoint spectator systems
can stay factored.

The scheduler records an exhausted search against its current expression
and leaves the original factors available to other rules. The
[exhaustion test](../../test/quantum/canonical/simplification/factored.jl)
checks that this search happens once and consumes no logical steps.
The [cache test](../../test/quantum/canonical/simplification/counters.jl)
compares a repeated local word with a distinct one at equal logical cost.
Independent alternatives eliminated by grouping incur no charge.

The existing materializer `contraction_terms` remains in use only by
`direct_trace_terms` until stage 4.3. The perturbation code still uses
`contraction_words!` with its original system ordering. Scoped eligibility
under additional relations is a separate stage 4.1 concern. For example,
proving a guarded denominator nonzero discharges its domain condition
but can still leave an overlap symbolic, as in stage 2.

### Stage 3 verification

The stage 2 source fingerprint above is the comparison point. The stage 3
fingerprint is `04fd6450eddb1624aa7311bbc1f09d202328ccea489934e95663dc94a6d06426`.
The stage 3 tests use all permutations of three independent systems,
automatic and held adjoints, complex rational weights and all four
output shapes. Tests of sums of operators on different systems compare
each basis amplitude with an independently constructed Kronecker matrix.
The action of a single sum with atomic ket spectators keeps its existing
linear combination. Two independent ket sums stay factored, including
when a third system contracts to a scalar.

The [scaling script](../../benchmark/simplifier_scaling.jl) ran with five
warm samples and `-O0`. Both implementations were measured up to six
systems. The stage 3 run continued through 16. These counts include
the scheduler revisiting the one unresolved overlap.

| Two-term sums | Stage 2 independent | Stage 3 independent | Stage 3 with one unknown | Stage 3 correlated |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 2 | 4 | — |
| 2 | 4 | 4 | 6 | 2 |
| 4 | 16 | 8 | 10 | 2 |
| 6 | 64 | 12 | 14 | 2 |
| 8 | — | 16 | 18 | 2 |
| 16 | — | 32 | 34 | 2 |

At 16 systems the independent run peaked at two pending alternatives
and allocated 626,448 bytes. With one unresolved overlap it also peaked
at two and allocated 1,523,520 bytes. These counts concern projections
onto product states. An arbitrary connected sum can still have many
distinct outputs.

The final suite passed **6,481 checks**. The runtime probe recorded
no formal backend calls for ordinary calculations. Both explicit controls
registered calls. All 20 V2 code cells passed in a fresh Julia process.
The 28 unrounded amplitudes matched the stage 2 reference on warmup,
three top-level repeats and the final check. The short example also
passed its notebook assertions.

| Warm calculation | Stage 2 ms | Stage 3 ms | Stage 2 bytes | Stage 3 bytes |
| --- | ---: | ---: | ---: | ---: |
| Six independent projected sums | 3.041 | 0.311 | 977,328 | 171,200 |
| Six systems in two correlated terms | 0.317 | 0.357 | 213,920 | 208,128 |
| 32 repeated local products | 7.369 | 9.107 | 10,018,400 | 11,643,136 |
| 32 distinct local products | 7.468 | 8.859 | 10,264,800 | 11,904,800 |
| 32 distinct ket summands | 1.265 | 0.593 | 1,314,224 | 859,552 |
| 28 dressed amplitudes excluding display | 12.075 | 14.203 | 9,251,848 | 9,484,648 |
| Fock action | 1.962 | 2.566 | 1,551,864 | 2,252,320 |
| Fock matrix element | 0.592 | 0.542 | 402,536 | 413,464 |
| H5 coupler transition | 4.366 | 4.814 | 1,850,496 | 1,976,320 |

The first five rows use the scaling script. The dressed calculation uses
seven warm samples at default optimization and recorded zero compilation
time. Fock and H5 use the same settings as in stage 2. Independent
projections benefit most. For repeated open products the scheduler
visits 34 nodes instead of 98, but grouping and validating residuals
still increase overall allocations. Keep that case, Fock actions and the
dressed benchmark in the next performance comparison.

### Stage 4 implementation

The [scoped cases](../../test/quantum/canonical/simplification/scoped.jl)
exercise the difference between a missing premise and an irrelevant
one. Let `a0` and `a1` be orthogonal basis states. In
`a0' * (a0 + guarded_divide(1, d) * a1)`, dropping the second term
would erase the requirement that `d` be nonzero. Stage 3 retained an
inner product even after that requirement was met. Stage 4 keeps the
guard until it is discharged and then returns `1`. A caller's equation
about an overlap takes precedence over the default pairing. Fixed and
repeated indices in a parameterized rule can also use caller equations.
A later call without those equations sees the original expression.

The two-system projection onto a product of binary sums now takes
four branch visits with at most two alternatives pending. An unrelated
positivity assumption or scalar equation leaves both counts and the
logical step cost unchanged. For equal-valued eigenstates the overlap
can still be unknown. A partial resolution stays a projector.

The scheduler handles both local and joint reductions. Nested calls
reuse the remaining step count. They get separate caches when their
assumptions or algebra bindings change. The migration removed
`simplify_local_quantum`, `simplify_joint_quantum`,
`simplify_symbolic_basis_actions` and the old four-argument
`simplify_quantum` entry point when their last callers moved.

Trace contractions use the same component grouping, branch visitor,
local word contraction and weighted collection as open products.
A connected sum can feed its alternatives straight into the final
accumulator. A separate component can return a factored expression.
This replaces `direct_trace_terms` and `contraction_terms`. The trace
implementation still checks existence, cyclic movement, declarations
and the cost of explicit distribution. A low `max_terms` may therefore
leave a partial trace symbolic even when a factored evaluation would
be inexpensive. This preserves the caller's expansion limit.

#### Consumer checks

- [x] **Endpoints and realization.** `joint_word_groups` keeps scalar
  indices and the order of first appearance. An indivisible factor
  spanning multiple systems declines grouping. Endpoint and explicit
  map-generation tests passed.
- [x] **Perturbation.** `perturbation_words` still uses
  `contraction_words!` in the requested system order. Tests cover an
  empty spectator slot, degenerate blocks and the 28 V2 amplitudes.
- [x] **Parameter extraction and ordering.** The shared exchange law
  preserves interleaved products. The V2 notebook checks the nine bare
  parameters, the effective pair and the stored substitutions.
- [x] **Traces and statistics.** Declared and rebound traces, unknown
  dimensions, divergence, denied trace existence, implicit identities,
  retained labels, Bell matrices and purity passed. The new tests also
  compare independent and correlated reductions to exact dense matrices.
- [x] **Measurements and matrix elements.** `squared_norm` and
  `expectation` still build ordinary products. Tests compare a complex
  bra coefficient with a direct matrix element, leave an extra ket
  open and reject an incompatible matrix basis.
- [x] **Operator functions and frames.** Eigenvalue lookup, exact and
  held functions, finite conjugation, rotating frames, SW and RWA
  passed. The frame cancellation check keeps its second simplification
  because expansion and collection can expose further cancellations.
- [x] **Explicit transformations.** Scoped rewrites, substitutions
  across spaces, limits on expansion, ordered selection and wildcard
  matching retain their own checks. See the
  [consumer fixtures](../../test/quantum/canonical/simplification/trace_consumers.jl).

### Stage 4 verification

The stage 4 source fingerprint is
`9d6dcd67aaf5aab3d0cce149a9bd4547c24b1b88e2866cca416fffd46963fd2a`.
The [verification commands](#verification) used the same Julia 1.13.2
environment and optimization settings as stage 3. The full suite ran
with `-O0` and an outer test set. **All 6,567 checks passed.** The
runtime probe counted zero formal-map operations in 28 ordinary
calculations. Both explicit controls registered calls.

All four notebooks passed in fresh Julia processes. The 20 V2 cells
reproduced all 28 unrounded amplitudes on every projection run. The
top-level cell took a median 42.348 ms with `-O0`, including 18.212 ms
of compilation. At default optimization the warmed benchmark recorded
zero compilation, 14.459 ms in simplification and 0.004 ms in LaTeX
rendering. Its seven rows matched the stage 3 output byte for byte.

The [trace benchmark](../../benchmark/trace_scaling.jl) ran with
`-O0` and five warm samples against the stage 3 snapshot and stage 4.
Six independent binary sums require 12 branch visits with a peak of two
pending alternatives, with or without unrelated positivity. The
correlated case has only two alternatives from the start. In the
projection benchmark, 16 independent systems took 32 visits to
alternatives, or 34 with one unresolved overlap.

| Warm calculation | Stage 3 ms | Stage 4 ms | Stage 3 bytes | Stage 4 bytes |
| --- | ---: | ---: | ---: | ---: |
| Partial trace of six independent sums | 6.404 | 0.685 | 2,113,784 | 315,368 |
| Partial trace of two correlated terms on six systems | 0.552 | 0.554 | 309,296 | 331,872 |
| Six independent projections | 0.311 | 0.315 | 171,200 | 174,944 |
| 32 repeated local products | 9.107 | 8.447 | 11,643,136 | 11,648,720 |
| Bell partial trace | 0.112 | 0.159 | 110,416 | 165,584 |
| Full Bell reduction cell | 3.132 | 2.988 | 1,526,456 | 1,714,344 |
| Symbolic angular momentum ladder | 0.876 | 1.093 | 550,784 | 832,528 |
| Fock action | 2.566 | 2.519 | 2,252,320 | 2,256,304 |
| Fock matrix element | 0.542 | 0.633 | 413,464 | 419,880 |
| H5 coupler transition | 4.814 | 5.928 | 1,976,320 | 2,000,400 |
| 28 dressed amplitudes excluding display | 14.203 | 16.033 | 9,484,648 | 10,019,496 |

The Bell, ladder and dressed allocation increases repeated in fresh
processes. For stage 5, profile the branch callback's captured state,
the construction of retained trace words and the cost of validating
symbolic action coefficients. These are hypotheses about the extra
work. Check them independently while holding branch counts, step costs
and results fixed. Keep the shared scheduler and the signed-action
tests. Two fermionic signs must cancel, and a surviving unary minus
must keep its declared form.

### Stage 5 implementation

Both public overloads in [entrypoints.jl](../../src/quantum/formalisms/canonical/simplification/entrypoints.jl)
now call the scheduler directly. Trace, eigenvalue and grouped-word
calculations share `simplify_quantum(expr, ctx)` with that entry point.
The old forwarding call, recursive function walker, second pass over
opaque coefficients, joint action walker and shortcut for resolved local
words have been removed. The scaling benchmark expects the current
counters. The test fixtures call the public API directly and still use
independent dense matrices and exact oscillator formulas.

A product consisting of a single operator atom applied to a ket atom
can ask the declaration matcher immediately. This avoids building a
component traversal to rediscover the same action. The symbolic ladder
probe used four visits and one accepted edit before and after this
change. For an open product of independent factors, a family identity
requires another visit only if its left side could match a surviving
atom. This cut the Fock action from six visits to two with the same
six branches and logical cost of 13.

The [joint adjoint test](../../test/quantum/canonical/simplification/factored.jl)
also caught a limitation present in stage 4. With an unbounded ladder
operator, the action of `a'` on a declared basis ket could simplify
while the equivalent `state' * a` stayed unresolved. The open bra
contraction now uses the declared adjoint action on the actual ket and
conjugates its weight. The declaration grants no full-space adjoint.
An unsupported adjoint still fails, and a zero with an unresolved
denominator still carries the guard.

The traversal records positions when grouping the surviving factors,
avoids rebuilding positions for each alternative and reuses the
original endpoint data when validating the assembled result.
`purity` asks the trace evaluator to handle eligible sums once. A
ket or bra no longer incurs a lookup among operator adjoint laws.

#### Compilation at member lookup

A fresh Julia 1.13.2 process could spend minutes inferring the first
cell of the perturbation or device notebook. The test suite alone
missed this behavior. Smaller probes reproduced it at `left.fock(1)`
and `q1.N` before the first product. The first case alone also improved
when limiting constant propagation at the expression constructor, but
that change did not fix the second case.

The [canonical property accessor](../../src/quantum/formalisms/canonical/algebras/declarations.jl)
now keeps the heterogeneous member table behind a single
`Base.inferencebarrier` when invoking the named-member lookup.
The fast paths for fixed properties, rule tables and groups remain
direct. No notebook edit or change to the Julia compilation settings
is required. Keep testing both notebooks in fresh processes to exercise
the first access as well as the warm calculation.

### Stage 5 verification

The final source fingerprint is
`40614b1c1b1941995ae0eaea9d65cb4d70e0ad58148eb1fc892f041ca27a04a9`.
The [verification commands](#verification) used the Julia 1.13.2
[reference environment](#reference-snapshot). The full suite ran at
`-O0` in an outer test set. **All 6,574 checks passed.** The ordinary
runtime probe recorded zero formal-map calls in all 28 cases. Both
explicit controls registered calls.

Fresh processes passed both Symbolics import orders without IJulia.
The ambiguity check with Symbolics and SymbolicUtils found no method
ambiguities involving this package. The core, shared and custom
formalism checks also passed. There is no temporary comparison runner
or alternative scheduler. Distribution of a mixed product remains a
single rewrite inside the scheduler. The open bra correction described
above is the additional behavior change found during the audit.

All four notebooks passed in fresh processes with normal compilation.
The V2 device replay ran all 20 code cells and matched all 28 unrounded
amplitudes on each projection. At `-O0` the top-level cell took a median
41.475 ms over three repeats, including 18.825 ms of compilation.
The local VitePress build passed under `/SymbolicQuantumTheory/` with
a warning about minified chunks larger than 500 kB.

The table gives warm medians. The dressed benchmark uses default
optimization and seven samples. The scaling and trace scripts use
`-O0` and five samples for stages 4 and 5. The other probes use
`-O0` and three samples. Stage 0 predates the trace scaling script.

| Calculation | Stage 4 ms | Stage 5 ms | Stage 0 bytes | Stage 4 bytes | Stage 5 bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six independent projections | 0.315 | 0.317 | 975,808 | 174,944 | 158,720 |
| Partial trace of six independent sums | 0.685 | 0.557 | — | 315,368 | 315,128 |
| Partial trace of two correlated terms on six systems | 0.554 | 0.547 | — | 331,872 | 331,872 |
| 32 repeated local products | 8.447 | 8.526 | 8,078,656 | 11,648,720 | 11,500,880 |
| Sum of 32 terms | 0.584 | 0.589 | 1,481,360 | 888,592 | 870,048 |
| Four joint measurements | 0.960 | 1.021 | 492,072 | 575,624 | 558,120 |
| Joint flip | 0.101 | 0.097 | 47,440 | 62,704 | 58,624 |
| Symbolic angular momentum ladder | 1.093 | 0.908 | 563,856 | 832,528 | 466,480 |
| Bell partial trace over `a.space` | 0.159 | 0.118 | 110,400 | 165,584 | 121,888 |
| Full Bell reduction cell | 2.988 | 3.095 | 1,375,552 | 1,714,344 | 1,338,408 |
| Fock action | 2.519 | 1.964 | 1,146,504 | 2,256,304 | 1,788,584 |
| Fock matrix element | 0.633 | 0.571 | 402,600 | 419,880 | 411,560 |
| H5 coupler transition | 5.928 | 5.573 | 1,856,784 | 2,000,400 | 1,972,960 |
| 28 dressed amplitudes excluding display | 16.033 | 16.138 | 9,282,568 | 10,019,496 | 9,068,408 |

The table uses the isolated repeats for the measurement, Bell, Fock
and dressed probes. Allocated bytes matched the first runs. The first
dressed run took 17.305 ms. In isolation, simplification took 14.741 ms
and rendering took 0.004 ms with zero warm compilation. All seven rows
matched stage 4 byte for byte. The complete warm calculation still takes
longer than the 12.352 ms measured at stage 0.

Sixteen independent binary projections visited 32 alternatives, with
at most two pending. Leaving one overlap unresolved raised the count
to 34 with the same peak. Unrelated positivity and equation assumptions
left the local work counts unchanged. Repeated local products still
require visiting all 32 terms. Open products also have to group,
validate and reassemble their surviving factors. These costs remain
visible in the Fock and repeated-product allocations even after removing
the extra visits. A future optimization should measure that work while
preserving the local premises, endpoints and adjoint checks.
