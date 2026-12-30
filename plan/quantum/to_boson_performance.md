# `to_boson` performance log

This log follows the three-mode procedure in `testing/test.ipynb`. It covers
building the symbolic oscillator Hamiltonian through identity removal and
coefficient grouping. Dressed states, matrix conversion, and notebook
rendering are outside this measurement.

## December 27, 2026 baseline

[The runner](../../benchmark/notebook_to_boson.jl) reads the algebra, circuit,
and procedure cells from the notebook. It times each stage on the actual
output of its predecessor. The end-to-end sample calls
`to_boson(; order)(H)` and includes building the procedure and recording
its history. The stage and end-to-end medians are measured separately.

```sh
julia --startup-file=no --project=. --compiled-modules=existing -O0 -t1 \
  --heap-size-hint=2G benchmark/notebook_to_boson.jl 4 6 8 10 12 14
```

Julia 1.13.2, Darwin arm64, one Julia thread, optimization level 0, three
warm samples per successful order. Timings exclude notebook package setup
and render time. Allocation figures are cumulative Julia bytes per call.
The source SHA-256 for the extracted cells was
`59c202a26afd58b6117700bad83555cfe0b7087fa43e2dab02d794a2eb0ff725`.

| Cosine degree | Warm total | Julia allocations per call | Written groups | Distinct operator words |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0.581 s | 330 MB | 24 | 36 |
| 6 | 1.504 s | 888 MB | 36 | 57 |
| 8 | 2.873 s | 1,845 MB | 51 | 84 |
| 10, 12, 14, 16, 18 | First `simplify` exceeded the default rewrite budget | | | |

The groups column counts top-level summands after `collect_like_coefficients`.
Each group can contain several operator words. Degree 10 is the first tested
degree that fails. The failing samples stop partway through the procedure.
Degrees 16 and 18 were probed separately with one warm repeat configured.

| Stage | Degree 4 (ms) | Degree 6 (ms) | Degree 8 (ms) | Degree 8 allocated (MB) |
| --- | ---: | ---: | ---: | ---: |
| Construct procedure | 0.21 | 0.23 | 0.22 | 0.16 |
| Substitute oscillator expressions | 0.46 | 0.45 | 0.54 | 0.38 |
| Taylor replacement for qubit 1 | 0.46 | 0.62 | 0.67 | 0.62 |
| Taylor replacement for qubit 2 | 0.50 | 0.75 | 1.11 | 1.00 |
| Taylor replacement for coupler | 1.09 | 1.02 | 1.46 | 1.39 |
| First `simplify` | 257.13 | 765.37 | 1,378.19 | 741.45 |
| `expand` | 1.79 | 3.42 | 6.17 | 4.80 |
| Second `simplify` | 238.38 | 637.49 | 1,416.50 | 1,088.04 |
| Remove identity offset | 1.25 | 2.43 | 3.79 | 2.52 |
| Group like coefficients | 2.11 | 3.75 | 6.76 | 4.89 |

The two simplification passes account for about 99% of the summed warm stage
time and allocation at degree 8. The first pass is also the limit at higher
degrees. Optimize these passes before spending time on the three Taylor
target traversals or coefficient display grouping.

An independent degree-eight run with `-O2` took 2.342 s warm and allocated
1,791 MB per call. Its first and second `simplify` calls took 1.120 s and
1.206 s. Substitute `-O2` for `-O0` and pass only degree `8` to reproduce
that check.

### Scheduler counters

Collected in separate untimed runs using the same inputs as the measured
passes and the default 1,000-step budget. Replace the degree arguments in
the benchmark command with `counters 4 6 8 10` to reproduce this diagnostic.

| Degree | Pass | Node visits | Accepted edits | Charged steps |
| ---: | --- | ---: | ---: | ---: |
| 4 | First | 2,185 | 31 | 63 |
| 4 | Second | 1,130 | 29 | 56 |
| 6 | First | 5,185 | 37 | 204 |
| 6 | Second | 2,360 | 125 | 173 |
| 8 | First | 9,526 | 43 | 597 |
| 8 | Second | 4,106 | 173 | 248 |
| 10 | First, stopped at the budget | 11,226 | 36 | 993 |

The degree-eight first pass visits more nodes and charges more steps. The
second pass accepts more edits and allocates more bytes. The current cache
hit counter was zero in these runs. These counters identify where to profile
each pass and do not attribute the cost of individual edits.

A degree-ten diagnostic with `SQT_BENCH_DIAGNOSTIC_MAX_STEPS=2000` completed.
The two passes charged 1,485 and 401 steps and the final result contained 117
distinct operator words. This was a work-count diagnostic. The standard
procedure and the benchmark timings use the default budget.

## Order operator words before simplifying coefficients

Start in the existing path for declared scalar commutators. The ordering
table already uses a tuple of operator powers as its key. It currently
multiplies symbolic weights and adds them into that table during insertion.
Keep the power tuples and change how the weights accumulate.

1. Separate the operator factors from their scalar weights. Carry the
   original scalar expressions and their conditions through ordering.
2. Build the ordered monomials using the proved exchange laws. For each
   monomial, accumulate contributions as products of the original weights,
   exchange coefficients, and exact integer multiplicities. Combine
   identical contributions with integer arithmetic while expanding.
3. Build and simplify one scalar coefficient per surviving ordered
   monomial. Reuse ordered powers within the same algebra binding and
   facts, with their step and term limits.

For `f*B*A + g*A*B` with `B*A - A*B = κ*I`, the `A*B` entry receives
`f` and `g`, and the identity entry receives `f*κ`. The scalar reduction
is then `simplify(f + g, facts)` and `simplify(f*κ, facts)`.

Check exchange premises and preserve denominator and domain conditions
during ordering. Bound the size of the queued contributions as well as
the number of operator monomials, since a single monomial can receive many
different scalar products. Compare exact coefficients, endpoints, and
conditions with the current degree-six through degree-ten references.
Measure both `simplify` passes and the retained contribution count so a
reduction in work in the first pass is visible end to end.

### December 27, 2026 implementation checkpoint

The first prototype kept exact multipliers separate from symbolic products
while building ordered words, then formed scalar expressions when emitting
the quantum sum. It also let linear right factors write directly to the
destination table. The table for pending symbolic products was dropped
after measurement. The direct insertion change was isolated for its own
comparison.

Five warm samples at `-O2` on Julia 1.13.2 and one thread, with the same
notebook source and baseline package snapshot for the before run.

| Degree | First `simplify` baseline | First `simplify` prototype | Full procedure baseline | Full procedure prototype | Full allocations baseline → prototype |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 686 ms | 646 ms | 1,216 ms | 1,206 ms | 878 → 883 MB |
| 8 | 1,193 ms | 1,133 ms | 2,484 ms | 2,467 ms | 1,825 → 1,806 MB |

The degree-eight first pass improved by about 5% in this run. The
end-to-end medians stayed within 1%. Degree 10 still required the raised
budget used to produce its reference.

An independent weighted-polynomial benchmark used `(x*P + y*Q)^n` with
`[Q,P] = 2I`. The prototype took 7.67 ms versus 5.80 ms at degree 6,
12.55 ms versus 11.43 ms at degree 8, and 15.45 ms versus 16.12 ms at
degree 10. Allocations fell by about 1% at each degree. The pending-product
tables made the common small case slower for little allocation savings.

#### Retained change

[`polynomial_multiply`](../../src/quantum/formalisms/canonical/transformations/ordering_polynomials.jl)
now accumulates an identity or single generator into the destination
table directly. The insertion still charges each crossing and preserves
the order in which terms reach the table.

| Degree | First `simplify` baseline → direct insertion | Full procedure baseline → direct insertion | Full allocations baseline → direct insertion |
| ---: | ---: | ---: | ---: |
| 6 | 686 → 636 ms | 1,216 → 1,173 ms | 878.0 → 878.2 MB |
| 8 | 1,193 → 1,106 ms | 2,484 → 2,324 ms | 1,825 → 1,779 MB |

The direct insertion run used three warm samples at the same `-O2`
settings as the five-sample baseline. These are one set of before and
after medians. Degree 10 still hits the default limit in the first pass.
The weighted-polynomial allocation figures fell from 5.36 to 5.23 MB,
9.43 to 9.18 MB, and 15.19 to 14.75 MB at degrees 6, 8, and 10.
Runtime varied by degree.

The retained change matched all 57, 84, and 117 Hamiltonian coefficient
entries and all 9, 12, and 15 wildcard entries against the frozen
baseline at degrees 6, 8, and 10. Endpoints, conditions, and procedure
history matched. The degree-ten comparison used a 2,000-step budget in
both versions. All 285 focused ordering and operator-function assertions
passed.

In the frozen degree-eight CPU profile, the first simplification visited
`scheduled_action`, `normalize_declared_basis_product`, and
`quantum_product_coefficients` more often than `bound_ordering_step`.
The second pass also spent substantial time under
`simplification_path_check`. These are inclusive samples. They motivate
measuring redundant normalization and path validation as well as the
ordering table.

**Normalization** groups the scalar factors and signs of a product so a
rule can inspect its operator word. For example, `(2*A)*(3*B)` becomes
`6*A*B`, with the written operator order intact.
**Validation** checks the replacement and the rebuilt parent against their
input and output boundaries and pending conditions. A valid rewrite of a
child can still change a condition on the enclosing product. Reuse the
proof data of unchanged children under the same facts, then compare the
rebuilt parent's boundaries and conditions.

A separate test skipped basis-product normalization when a direct-factor
check established that it would leave the expression unchanged. With the
operator-first prototype as the control, the degree-eight simplify
medians moved from 1,075 and 1,172 ms to 1,119 and 1,188 ms. Full-procedure
allocations increased by 14.7 MB. That change was reverted. Basis work
and path validation remain candidates for a larger change.

### December 27, 2026 prefix reuse checkpoint

The ordering pass now reuses completed powers of the same factored operand
within a simplification call. The cached table is independent of the
scalar prefactor of each Taylor term. A hit still checks the active
operator order, scope, facts, and capacity. The cache retains the longest
usable prefix for each operand and has a bound on retained terms.

| Degree | First-pass charges before | First-pass charges with reuse | Prefix hits | Fresh power multiplications |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 204 | 168 | 6 | 24 |
| 8 | 597 | 423 | 9 | 30 |
| 10 | 1,485 with diagnostic budget | 921 at default | 12 | 36 |

The second pass charged 173, 248, and 401 units at the same degrees.
Degree 10 completed with the default 1,000-step budget and retained 117
distinct coefficient keys. Its full timed sample after stage warm-up
took 5.25 s and allocated 3.75 GB cumulatively. The runner stopped repeats
at its 3 GB post-sample guard. Treat this as a single timing sample.

The separate parent-validation memo keeps exact proof and condition
entries for unchanged descendants of sums within one simplification
call. It still compares the rebuilt parent's endpoints and conditions.
The cache has bounded insertion and uses the same scope and facts
throughout a call.

At degree eight, a separately instrumented comparison on the same
prefix implementation measured the following recursive calls.

| Pass | Formal proof computations, before → after | Condition visits, before → after |
| --- | ---: | ---: |
| First `simplify` | 47,560 → 34,103 | 30,862 → 13,331 |
| Second `simplify` | 127,371 → 9,281 | 160,107 → 6,908 |

The second pass reused 15,593 proof entries and 15,596 condition entries.
All 84 coefficient entries, endpoints, and pending conditions matched
the comparison run. In an isolated `-O2` test of the memo before combining
it with prefix reuse, the second pass went from 1.201 s and 1,049 MB to
1.072 s and 887 MB across five warm samples.

#### Paired notebook run

Alternated the direct-insertion baseline and the combined prefix and
validation changes in A/B/B/A order. Each batch ran three warm
`to_boson(;order=8)(H)` calls, with one collection outside the batch.
Both versions used the same notebook source, Julia 1.13.2, `-O2`, and one
thread. The pooled medians across six calls per version were:

| Degree-eight procedure | Warm median | Allocated per call |
| --- | ---: | ---: |
| Direct-insertion baseline | 2.507 s | 1.813 GB |
| Prefix and validation reuse | 2.308 s | 1.629 GB |

Time samples ranged from 2.349 to 3.050 s for the baseline and 2.280 to
2.370 s with both changes. The measured median fell by about 8%, and
allocations fell by about 10%. The degree-ten default-budget result is
the larger change in reachable order.

The combined version matched all 57, 84, and 117 Hamiltonian coefficients
and all 9, 12, and 15 wildcard coefficients at degrees 6, 8, and 10.
Endpoints, pending conditions, and procedure history matched the reference.
Degree ten used its default budget on the combined version and the raised
reference budget on the baseline.

### December 27, 2026 normalization and batching checkpoint

Reuse a normalized product between basis action and coefficient extraction
within the same scheduler visit, provided the product revision is identical.
For sums of eligible products of affine operator factors, collect ordering
edits in private term storage and check the rebuilt sum as a batch. Branches
with competing rules continue through the ordinary scheduler. If a
speculative batch exhausts its step or term budget, discard it and let the
ordinary traversal retry in its usual order.

A paired A/B/B/A run of the same degree-eight notebook procedure compared
prefix and validation reuse with that version plus normalization and
batching. Six warm samples per version on Julia 1.13.2, `-O2`, one thread,
gave the following pooled medians.

| Degree-eight procedure | Warm median | Allocated per call |
| --- | ---: | ---: |
| Prefix and validation reuse | 2.376 s | 1.618 GB |
| Plus normalization and batching | 1.906 s | 1.463 GB |

Time fell by about 20% and cumulative allocations fell by about 10%.
The run remains above the 1.70 s and 1.25 GB targets.
In three separately timed warm samples per pass, the first `simplify`
went from 1.413 s and 720 MB to 0.857 s and 602 MB. The second went from
1.226 s and 883 MB to 0.948 s and 845 MB. The second pass is now the
larger allocation target.

First-pass visits fell from 9,526 to 7,493 at degree eight and from 18,160
to 12,977 at degree ten. The first pass charged 465 and 960 steps,
respectively, both within the default 1,000 steps. The exact comparison
matched all Hamiltonian and wildcard coefficients at degrees 6, 8, and 10,
along with endpoints, pending conditions, and procedure history.

#### Second-pass allocation profile

On the same degree-eight input, Julia's allocation profiler sampled 37,067
allocations at a 0.2% rate. By allocated type, `QExpr` wrappers accounted for
5.9% of sampled bytes and `CanonicalAtom` payloads for 2.8%. The three largest
tuple types, all carrying nested space data for identity or hashing,
accounted for 26.5%. An operator wrapper is 32 bytes shallow. The complete
input and output each have a reachable size of about 204 KB, including
shared algebra data.

By nearest package stack frame, hashing and construction of expression or
atom identity accounted for 48.4% of sampled bytes. Product-coefficient
normalization accounted for 11.7%, and endpoint and path construction for
at least 9.5%. These stack-frame buckets exclude one another. Parent
validation invokes both hashing and endpoint construction, so its inclusive
cost overlaps those categories. Prioritize avoiding repeated identity and
path construction for unchanged children before shrinking the wrappers.

#### Reuse validated sum endpoints

Ordinary simplification preserves exposed input and output boundaries,
including pairings. Explicit substitution can change the systems when the
replacement and resulting expression are compatible. A closed contraction
may eliminate an internal path while preserving the exposed boundaries.

An active simplification visit now retains the validated endpoints of a
formal operator sum. A child replacement with the same input and output
boundaries preserves the union contributed by the sum, including when a
nested operator sum is flattened. The scheduler can reuse those endpoints
while continuing to check the new formal word and pending conditions. If
the child's endpoints differ, it checks the entire sum so scalar promotion
and shared support continue to work.

At degree eight, the paired warm notebook run reduced allocations from
1.491 GB to 1.359 GB per call. Median elapsed times were 1.784 s and 1.728 s,
with overlap between the samples. In separate stage measurements, the
first `simplify` went from 602 to 565 MB and the second from 873 to 779 MB.
The two degree-eight passes reused the sum's endpoint data 57 and 76 times.
At degree ten they reused it 57 and 109 times. The visited nodes, accepted
edits, and rewrite costs matched the control at both degrees.
The exact notebook comparison matched coefficients, wildcard selections,
endpoints, pending conditions, and history at degrees 6, 8, and 10.

#### Degree-twelve rewrite budget

The first `simplify` pass failed with the default 1,000-step limit.
At a diagnostic limit of 5,000, it charged 1,818 steps and the second
pass charged 512. The insertion recurrence charges 581 crossings for
successive powers through degree twelve of each two-generator boson
quadrature, accounting for 1,743 of the 1,818 first-pass steps. The
recurrence already combines repeated words. A direct normal-ordered
finite sum for proved scalar commutators could emit each monomial once
and let the budget reflect actual bounded work.

#### Direct normal ordering of affine powers

The polynomial ordering path now emits the ordered terms of eligible exact
affine powers directly from the scalar-commutator formula. A scalar offset
and pairwise scalar commutators contribute the coefficients of a scalar
exponential. The operator powers are then enumerated once per Taylor degree.
For this path the work limit charges emitted monomials. Traced ordering
still applies individual exchanges.

The notebook comparison matched the reference exactly at degrees 6, 8, 10,
and 12. Degree twelve matched all 156 Hamiltonian and 18 wildcard
coefficients, with the same endpoints, pending conditions, and history. It
now completes under the default rewrite budget. Warm degree-twelve medians
with both variants timed at the raised budget were 5.380 s and 4.683 GB for
the control and 5.475 s and 4.680 GB with the formula. The lower budget cost
extends the reachable order; the timed run showed no material speedup.
First-pass work charges fell from 960 to 336 at degree ten and from 1,818
to 483 at degree twelve. Second-pass work charges were unchanged.

#### Normal-ordering rounds for standalone sums

A standalone operator sum can apply one proved scalar exchange to each
eligible plain word in a round. Collect generated words with matching
siblings so cancellations can happen before the next round. Resume the
ordinary scheduler between rounds so rules on the rebuilt sum keep their
priority. The new round is disabled under a product. An exhausted scan is
remembered across child edits so already ordered sums do not have to scan
all siblings after each coefficient change.

A flat sum of six inverted boson words paired with their negative leading
normal-ordered words reduced to the same eight exact terms. Across seven
warm `-O2` samples per version, time went from 87.7 to 26.7 ms and allocations
from 74.4 to 21.8 MB. The new path used nine rounds, with 111 scheduler
visits instead of 3,625.
The transmon notebook used no plain-word rounds at degrees ten and twelve.
All tracked rewrite work remained the same, and exact coefficients,
wildcard selections, endpoints, pending conditions, and history matched at
degrees 6, 8, 10, and 12 under the default budget.
The degree-eight overhead check measured 1.632 s and 1.360 GB with finite
ordering alone and 1.570 s and 1.341 GB with rounds enabled, over three
warm calls per version.

#### Degree-twelve CPU profile

On the warmed recipe at the default budget, a 1 ms sampling profile
recorded 1,932 stacks in the first `simplify` and 2,589 in the second.
The first pass spent 49% of its samples in scheduled action handling.
About 25% of all first-pass samples included product normalization in
that path, and 16% were in the separate coefficient stage.

The second pass spent 48% of its samples in rebuilt-sum validation.
The whole-sum equality check alone accounted for 37% of second-pass
samples. It groups and hashes the words by system. The parent check had
954 samples with hashing and only eight with child endpoint comparison.
Scheduled action handling accounted for another 30% of second-pass samples.
The ordering hook had about 6% and 2% of samples in the first and second
passes, respectively.

#### Compare a rebuilt sum at the changed slot

When a rebuilt sum keeps its arity, every unchanged sibling stays in the
same slot, and the replacement stays in the same canonical systems, its
no-op check compares only the replaced child. Flattening or a change in
support uses the whole-sum comparison. Endpoint and pending-condition
checks still use their own evidence.

In four warm degree-twelve second-pass samples per version, median time
fell from 3.402 to 1.981 s and allocations fell from 2.961 to 1.096 GB.
The scheduler reused the changed-slot equality proof 148 times, with the
same rewrite count and work budget in both versions.
Multi-system equality also compares the ordered subsequences for each
system and the scalar subsequence directly. It no longer constructs sets
of grouped words for equality. Canonical leaf hashes use the operation,
recognizable labels, and available named endpoint hints. Exact equality
still resolves collisions and Core `Map` hashing is independent of this
canonical-expression hash.

#### Reuse identical scalar reductions

At degree twelve the second pass starts with 169 terms. Only nine written
operator words occur twice, while 72 exact scalar weights occur on two
different words. Instrumenting the product-coefficient reducer found 994
calls with 285 distinct exact signed coefficient-and-relations keys.

A bounded per-call memo reuses the same reduction at a scheduled product
under unchanged relations and the same expansion mode. In four isolated
warm second-pass samples per version on top of changed-slot equality,
the median fell from 1.981 to 1.540 s and from 1.096 to 0.921 GB.
With the combined changes at the default degree-twelve budget, the warm
second-pass median was 1.382 s and 0.921 GB over four calls. The full
recipe including construction and history had a median of 3.203 s and
2.190 GB over three calls.

#### Remaining degree-twelve hotspots

A warmed profile of the combined code at the default budget measured
the two `simplify` stages at 1.445 s and 1.346 s. Scheduled action handling
appeared in 41% and 38% of stacks, including tests for symbolic adjoints,
basis-rule matching, and product normalization. Exact scalar reduction
appeared in 17% and 18%. Rebuilt-sum validation appeared in 5% and 22%,
with pending-condition collection accounting for around 11% of all
second-pass samples. These are inclusive sample shares.

First test ruling out state-only actions on certified operator-only words.
Next test reusing the pending-condition contribution of unchanged siblings
so a child edit does not reassemble both full condition sets. For larger
orders, benchmark collecting different Taylor degrees in one ordered-word
table before allocating expression nodes and normalizing the combined
weights. Preserve the original cutoff, rule precedence, and domain guards.

#### Skip state-only searches on flat operator words

The scheduler now recognizes flat products of scalar and operator leaves,
including adjointed operator leaves. It skips basis actions and overlaps
that require explicit states on these products. Checked product
normalization still runs, and expressions that can contain a state,
including nested sums, use the ordinary action path.

On the degree-twelve notebook at the default budget (`-O2`, one thread),
matched warm medians for the full recipe fell from 2.969 to 2.341 s and
from 2.189 to 1.594 GB over three calls per version. The first simplify
went from 1.504 to 1.139 s and the second from 1.366 to 1.193 s. All
measured timing ranges were separated in this run.
The exact notebook checks passed at degrees 6, 8, 10, and 12, and all
608 focused ordering and simplification checks passed.

#### Validate only changed pending conditions in a sum

Formal sum rebuilds now compare the old and new child's cached conditions.
Equal condition tuples preserve the sum's requirements immediately. For
different tuples, only conditions in the symmetric difference need to be
found in the unchanged siblings. Flattening a sum preserves the union of
its leaf conditions. The method uses the existing per-call cache under
fixed facts.

In warm degree-twelve measurements at the default budget, the second
`simplify` went from 1.193 to 1.062 s and from 712 to 696 MB. The full recipe
went from 2.341 to 2.169 s and from 1.594 to 1.553 GB. The first simplify
time was within variation. All 480 focused simplification checks passed.

#### Combine contributions across Taylor degrees before building terms

The early ordering pass can merge exact local polynomial tables with
matching ranks, pairings, and active relations. It retains the first written
position of each ordered monomial and materializes the combined weight
once. A canceled group retains a typed zero to preserve its support. The
Taylor cutoff continues to apply to the degree before normal ordering.
Guarded or unsupported branches use the existing branch path.

At the default degree-twelve budget, warm `-O2` medians for the first
`simplify` fell from 1.143 to 0.758 s and from 820 to 563 MB. The full
recipe fell from 2.169 to 1.809 s and from 1.553 to 1.297 GB across three
calls per version.
The first pass computed 405 affine table entries and materialized 159
grouped expression terms. Scheduler visits fell from 21,116 to 13,421.
Exact coefficients, wildcard selections, endpoints, pending conditions,
and history matched at degrees 6, 8, 10, and 12.

#### Profile after combining Taylor degrees

At degree twelve the second `simplify` remains the largest stage, with
a warm benchmark median of 1.012 s and 695 MB. The first took 0.758 s
and 563 MB. In a separate 1 ms sampling profile, exact scalar reduction
appeared in 26% of both passes' sampled stacks. The second pass spent
32% of its samples in scheduled action handling. Most of those samples
were product normalization. None included basis-rule matching.
Parent validation accounted for 16% of second-pass samples, primarily
proof of admissible operator structure. Pending-condition collection and
hashing each appeared in only three of the 118 parent-validation stacks.

In a separate allocation sample, tuples made up 21% of sampled bytes in
both passes. In the second pass, expression wrappers accounted for 16%
and canonical atoms for 5%. Garbage collection appeared in about 4% of
CPU samples. The benchmark figures count cumulative allocations.

#### Plan for private term slots

1. Identify a conservative set of already ordered operator terms under the
   active algebra and facts. Confirm which terms in the second notebook
   `simplify` pass can use that path. Let the scheduler handle held, state,
   guarded, and competing-rule cases when the slot path lacks a proof.
2. Store each eligible term's weight separately from its original operator
   factors in private work storage. Reuse the existing exact scalar
   normalization under the active relations. Edit only the weight during
   this pass and reuse the original term on a no-op. Use a word table only
   when a transformation needs to merge equal words.
3. Preserve the original word's boundaries and written factor order. Check
   pending scalar conditions before committing any edit and preserve the
   support of zero terms. Materialize replacements at the batch boundary
   after checking rule priority and available work budget. If the proof
   fails, give the original expression to the ordinary scheduler.
4. Compare exact coefficients, wildcard selections, endpoints, conditions,
   and procedure history at degrees 6, 8, 10, and 12. Measure warm stage and
   full-recipe timings and allocations on the pinned notebook, and run the
   focused simplification, ordering, and operator-function regressions.

The first implementation applies to eligible signed local words in a
top-level sum. It carries each coefficient through exact normalization in
private storage and then builds its replacement once. The scheduler can
reuse an unchanged or normalized slot while the exact term remains in its
position. Unresolved guards, identities, support changes, and competing
rules use the ordinary checked scheduler.

At degree twelve, slots staged 126 child edits and the second `simplify`
visited 1,407 nodes instead of 10,220 at the same 512-step logical cost.
A staged comparison measured 695 MB down to 269 MB of allocations in
that pass. In a separate near-time warm comparison of the full recipe,
the medians across three calls per version were 1.854 s and 1.296 GB
for the control and 1.564 s and 0.871 GB for slots.
The exact comparison matched coefficients, wildcard selections, endpoints,
pending conditions, and history at degrees 6, 8, 10, and 12 under the
default rewrite budget.

#### Plan for handing Taylor weights to private slots

1. Locate the merged Taylor tables in the actual first `simplify` pass.
   Record which have an enclosing scalar product and where the materialized
   terms are revisited. Pin the current implementation as the control.
2. For a table entry that can use the ordered-slot path, apply the existing
   scalar normalizer to the combined weight before building a term. Use the
   active facts and preserve the ordered factors, pairing, and pending
   conditions. Leave ambiguous, zero- or unit-producing changes to the
   current checked path.
3. Hand the resulting immutable term to its active scheduler visit with
   the evidence used for normalization. Reuse it only in its certified
   position while the exact term and active context still match. Charge
   the original ordering and coefficient work and let the scheduler handle
   enclosing products and any later changes.
4. Compare exact outputs, ordering and slot counters, and warm stage and
   whole-recipe allocation and time. Keep the handoff only if the measured
   benefit justifies the extra scheduling state.

After profiling this slice, evaluate reusing the proof for an exact
operator word across different scalar weights in the same binding and
facts. Keep guard checking on the coefficient. If scalar-prefactored sums
still dominate, test attaching the prefactor in private weight storage
when the existing scheduler would distribute it. Verify written factor
order, guard preservation, and the procedure's intermediate results.

The first slice attaches finalized weights to generated terms in a sum
inside a product. Its certificates belong to the exact terms at those
positions in the active visit. The parent handles the surrounding product
through the existing scheduler.

In the degree-twelve comparison the first pass handed off 126 terms and
visited 11,187 nodes instead of 13,311 at the same 471-step logical cost.
Its warm median allocations fell from 563.6 to 514.9 MB. Total allocations
fell from 871.0 to 822.2 MB, with elapsed medians near 1.49 s in both
versions. Exact notebook outputs matched at degrees 6, 8, 10, and 12.

#### Reuse symbolic-adjoint evidence across operator words

Action scheduling now reuses the symbolic-adjoint check for a small set of
exact canonical leaves within each simplification context. Different words
and scalar weights can refer to the same leaf. The memo uses leaf identity
and retains at most 16 entries. Coefficients and pending conditions still
follow the same checks. Nested contexts with changed scope or facts start
with fresh proof storage.

The degree-twelve control diagnostic counted 24,381 symbolic-adjoint leaf
checks with ten exact keys in the first pass, and 3,846 with six keys in
the second. The exact notebook comparison and focused ordering and
simplification tests passed.

In three warm degree-twelve recipe samples per version, allocations fell
from 822.3 to 773.6 MB, almost entirely in the first `simplify` pass
(514.9 to 466.4 MB). Elapsed medians fell from 1.872 to 1.422 s in this
pair. The second pass also got faster with similar allocations, so the
allocation reduction is the clearer isolated result.

A scratch trial also cached whole operator-word proofs across scalar
weights, keyed by exact factors after the scalar prefix. Compared with the
leaf cache alone, full-recipe medians were 1.393 versus 1.390 s and 773.6
versus 775.8 MB. The additional table did not pay for itself and was not
included in the implementation.

#### Scalar-prefactored sums

At degree twelve, both `simplify` passes left scalar-prefactored operator
sums factored until the explicit `expand`. That step distributed three
scalar-prefactored sums of 49 terms. It took about 14 ms and allocated
13.6 MB, out of 1.303 s and 774 MB for the full recipe. Moving this work
to an earlier simplification pass would change the recipe's intermediate
expressions.

The existing slots after expansion multiplied 147 nontrivial scalar
pairs using 84 distinct exact ordered keys. A prefactor multiplication
memo could reuse 63 of those calls. The current scalar reduction memo
applies after multiplication, so this is a separate opportunity.

The scratch memo yielded second-pass medians of 0.653 s and 268.496 MB,
compared with 0.632 s and 268.498 MB. Full-recipe allocations stayed near
774 MB. These measurements did not justify retaining the memo.

#### Parallel table and slot work

Prepare the written key or slot order on the calling task, then freeze
that layout for the worker loop. Assign each output index to one worker.
Any contributions to the same ordered word are combined in a fixed order.
Workers use private scratch and write to disjoint positions in an ordinary
vector. Charge the work budget and commit checked replacements serially.

Test both finite polynomial coefficients and private term slots. Keep the
serial path for small batches and for arithmetic whose concurrency cannot
be established. Compare exact results, pending conditions, and budget
behavior across thread counts. Report warm recipe time alongside slot and
table work so scheduling overhead is visible.

The degree-6, 8, 10, and 12 notebook results matched the reference exactly
with four Julia threads, including the selected coefficients, endpoints,
domain conditions, and procedure history. Neither worker loop ran for
those inputs. The degree-12 recipe took 1.37 s and allocated 774 MB in
the four-thread run. The pre-change single-thread control took 1.35 s and
allocated 774 MB. The degree-12 symbolic coefficient reductions use the
serial path because the pinned SymbolicUtils version lazily updates
metadata on shared nodes.

For an isolated exact-numeric table with 3,721 entries, the serial
emitter took 3.69 ms and the four-thread emitter took 2.38 ms in the
same process. Both emitted identical ordered coefficients. Full simplify
timings on the smaller 289-entry table and 160-slot sum did not show
a speedup.

## Implementation plan

The first delivery is a faster `to_boson` through the existing `simplify`
entry point. Start with factored local operator polynomials whose declared
exchange laws have scalar corrections. Apply the same representation to
ordinary polynomial arithmetic and Taylor expansions of `cos`, `sin`, and
`exp`. The algebra's existing rewrite rules handle branches outside this
case.

### 0. Pin references and profile the two passes

- Capture the inputs to both `simplify` calls from the actual procedure.
  Profile CPU time and sampled allocations on these warmed inputs at
  degree eight in separate runs from the timing samples. Attribute work
  to ordering, scalar arithmetic, scope and path validation, and rebuilding
  quantum expression nodes.
- Use [the notebook runner](../../benchmark/notebook_to_boson.jl) for the
  full workflow. Record the notebook source digest, Julia options, step time,
  bytes, node visits, charged steps, and output words. Record first-call
  compilation separately. Add temporary counters for table updates, actual
  exchange lookups, and scalar contributions materialized where needed
  to explain the profile.
- Check the current results at degrees 4, 6, and 8. For degree 10, use
  the diagnostic reference with a 2,000-step allowance and compare its
  coefficient table with an independent normal-ordered expansion. Use
  positive symbolic phase scales when testing exact equality across
  different radical forms. The 36, 57, 84, and 117 distinct words at
  degrees 4, 6, 8, and 10 are useful checks alongside exact coefficient
  equality.
- For acceptance timings, take at least five warm samples on the same
  machine and Julia process settings. Use the measured `-O2` degree-eight
  baseline of 2.342 s and 1.791 GB for end-to-end targets. Rerun the
  baseline and candidate under the same conditions for acceptance.
  Keep the `-O0` sweep as a second check on order scaling.

### 1. Accumulate the operator words first

Targets in [`ordering_polynomials.jl`](../../src/quantum/formalisms/canonical/transformations/ordering_polynomials.jl)
are `polynomial_insert`, `polynomial_multiply`, and
`polynomial_coefficient!`. The handoff to the current expression model is
`ordered_polynomial_branch`. Use [`ordered_weight_and_word`](../../src/quantum/formalisms/canonical/transformations/coefficients.jl)
as the starting point for scalar separation and instrument the
[`add_quantum_scalars` and `multiply_quantum_scalars`](../../src/quantum/formalisms/canonical/runtime.jl)
calls avoided by the prototype.

1. Retain the existing ordered power key. Store each coefficient as
   a sum of pending scalar products, with an exact multiplier for every
   distinct product. Intern weights and exchange constants within the
   calculation if doing so measurably reduces allocations. Keep a direct
   path for exact numeric coefficients.
2. Have insertion produce the reordered word and the lower-degree words
   with their exchange factors. When the right-hand factor is one
   generator or a linear sum, insert into the destination table directly.
   This removes the temporary table per pair of left and right terms.
   General polynomial multiplication can use the same representation.
3. Combine structurally identical scalar products with exact arithmetic.
   Record signs and retain pending conditions when canceling weights. Bound both
   the number of ordered words and the distinct pending products, including
   products retained in intermediate tables. Use the existing guarded
   path when a scalar operation needs an unresolved premise.
4. Build at most one scalar sum per ordered word when leaving the
   polynomial branch. Send each sum through the existing scalar reducer
   once where the caller already asks for simplification. Preserve
   `order_operators` coefficient and trace behavior. Materialize public
   `QExpr` values at the usual boundary.

First gate. At degree eight, target at least a 25% drop in first-pass
allocations, from 739 MB to about 555 MB or below, with a measured reduction
in scalar arithmetic calls. Check both passes before keeping the approach.
A smaller first-pass number can hide work shifted into the second pass.

### 2. Share power tables and ordering evidence

Targets are `polynomial_ordered_table`, `ordered_polynomial_branch`, and
`polynomial_exchange_constant` in the polynomial ordering file, plus
`bound_ordering_step`, `default_operator_order`, `ordering_ranks`,
and `simplification_polynomial_ordering_allowed` in
[`ordering.jl`](../../src/quantum/formalisms/canonical/transformations/ordering.jl).
Check repeated relation filtering in
[`quantum_rewrite_relations`](../../src/quantum/formalisms/canonical/transformations/rewriting.jl).

1. Share successive ordered powers across Taylor summands of the same
   factored operand. For a series through degree eight, build a lower
   ordered power once and extend it for subsequent powers. Use the
   factored operands from `operator_series_expansion` in
   [`series.jl`](../../src/quantum/formalisms/canonical/operator_functions/series.jl).
   General repeated factors should use the same multiplication path.
2. Hold only prefixes needed by remaining consumers or bound their cache
   size. Reuse immutable tables or isolate mutable ones. A reused table
   must have the same operand, binding, scope, active relations, and
   declared rank order. Keep this work local to the simplification call.
3. Reuse prepared ranks, relevant-rule checks, and proved pair exchanges
   in that context. Measure whether already ordered or unranked terminal
   words can exit before rebuilding ranks and filtering relations. Keep
   condition checks for any exchange whose premises depend on the current
   expression.
4. Record actual table insertions, updates, cache reuse, and charged work.
   Audit grouped crossings only after reducing repeated work. A group of
   identical crossings can be accounted for as a bounded table operation
   if the scheduler and trace contracts permit it. The default limits
   continue to protect ungrouped exchanges, live branches, and retained
   scalar products.

Second gate. Target degree eight first-pass time of **0.75 s** and
allocations of **500 MB** at `-O2`. Degree ten should reproduce its exact
reference at the default limit. Require reduced actual work and measured
time or allocations alongside any change in charged steps.

### 3. Reduce repeated scalar work in the second pass

Profile `scheduled_coefficient` and `simplification_after_children` in
[`scheduler.jl`](../../src/quantum/formalisms/canonical/simplification/scheduler.jl),
`formal_operator_product`, `quantum_product_coefficients`, and
`quantum_coefficient_at_node` in
[`local.jl`](../../src/quantum/formalisms/canonical/simplification/local.jl),
and [`reduce_exact_scalar`](../../src/core/symbolic/exact.jl).
For sums, compare the work in `collect_coefficients` and the
[`simplification context`](../../src/quantum/formalisms/canonical/simplification/context.jl).

- Use the measured call stacks to choose between reusing scalar reductions
  and collecting equal ordered words before reducing their scalar sum.
  Cache a reduction only under the same facts and expansion mode, and
  only while the conditions that justify it are available.
- Check whether already-normal monomials go through the same coefficient
  extraction and parent rebuilding repeatedly. Reuse the ordered word
  and its known scalar weight where the scheduler can prove that its
  children, scope, and conditions still apply. Preserve the existing
  action and rewrite priority on competing words.
- Keep `collect_coefficients` and `collect_like_coefficients` distinct.
  The first combines the weights of the same operator word. The second
  groups different words for display when their weights are alike. Compare
  written order and selection behavior as well as the final coefficient
  dictionary.

Third gate. Target degree eight second-pass time of **0.80 s** and
allocations of **650 MB** at `-O2`. Target the full degree-eight procedure
at **1.70 s** and **1.25 GB** or better. Treat these numbers as acceptance
targets for the prototype. Record the actual tradeoff if the profile
supports a different split. At degrees four and six, investigate any
repeatable regression above 10% in warm time or allocations.

### 4. Reprofile and choose any further work

- If tree work still dominates, profile `reduce_expression` and
  `rebuild_ordering_correction` before changing parent visits. Optimize
  repeated path checks only with evidence that a subtree's endpoints and
  pending conditions survived its last edit.
- Keep `QExpr` immutable so expressions can be shared, hashed, and used
  as dictionary keys. Within a simplification call, accumulate edits in
  private mutable term storage. Materialize a new sum once per eligible
  batch and validate its support and pending conditions before committing it.
- Test typed exponent keys and reusable insertion storage only if table
  allocation remains significant after the earlier work. For successive
  products, test alternating a read table and a writable table. Keep any
  table retained in the prefix cache read-only until the cache releases it.
  Compare small and higher-rank local algebras before changing exponent keys.
- Recheck `find_operator_series_target`, `substitute`, `expand`, and
  procedure construction only after rerunning the stage timings. They are
  small in the current benchmark. If repeated target traversal becomes
  material, share the traversal while preserving each target and history.
- Run the default sweep through degree 14 again and report the new frontier.
  Use the runner's sample guards and record the bottleneck at each failure.
  Use higher budgets only for isolated reference diagnostics.

### Correctness checks for every delivery

- Compare exact weighted words, identity and typed-zero support, domain and
  codomain, and unresolved conditions. Cover a non-unit and a symbolic
  scalar commutator, a coefficient with a pending denominator, distinct
  bindings with identical printed names, and a mixed-mode sum.
- Include a relevant competing product or adjoint rule, an unrelated
  declaration in the same algebra, a missing exchange law, and a held
  operator function. Check that the ordinary scheduler still applies its
  priority, including ket actions and restricted domains.
- Run the [simplification suite](../../test/quantum/canonical/simplification/runtests.jl),
  [ordering tests](../../test/quantum/canonical/ordering.jl), and
  [operator-function tests](../../test/quantum/canonical/operator_functions.jl).
  Check low `max_steps` and `max_terms`, cycle detection, and
  `order_operators(...; trace=true)`.
- Replay the actual wildcard selection using `testing/test.ipynb` and
  compare its diagonal coefficient table. For the tracked benchmark
  notebook, compare the degree-eight gap and dressed-state overlap.
  Verify procedure history and the identity-removal step. Record results
  under a new entry in this log so the December baseline stays comparable.

